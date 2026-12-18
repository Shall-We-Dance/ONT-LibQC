import hashlib, hmac, json, sqlite3, time
from contextlib import contextmanager
from pathlib import Path

ACTIVE = ('created','uploading','uploaded','queued','running','cancelling')
TERMINAL = ('succeeded','failed','cancelled','expired')

def token_for(secret, job_id):
    return hmac.new(secret.encode(),('job:'+job_id).encode(),hashlib.sha256).hexdigest()

def report_grant(secret, job_id, expires):
    expires=int(expires)
    signature=hmac.new(secret.encode(),f'report:{job_id}:{expires}'.encode(),hashlib.sha256).hexdigest()
    return str(expires)+'.'+signature

def valid_report_grant(secret, job_id, grant):
    try:
        expires=int(grant.split('.',1)[0])
        return time.time()<expires<=time.time()+3600 and hmac.compare_digest(grant,report_grant(secret,job_id,expires))
    except (ValueError,TypeError):return False

def client_key(secret, ip):
    return hmac.new(secret.encode(),('client:'+ip).encode(),hashlib.sha256).hexdigest()

class Store:
    def __init__(self,state):
        self.state=Path(state); self.state.mkdir(parents=True,exist_ok=True,mode=0o700)
        for child in ('uploads','reports','control'): (self.state/child).mkdir(exist_ok=True,mode=0o700)
        self.db=self.state/'control'/'jobs.sqlite3'
        with self.connect() as c:
            c.executescript('''
            PRAGMA journal_mode=WAL;
            CREATE TABLE IF NOT EXISTS jobs (
              id TEXT PRIMARY KEY, created REAL NOT NULL, updated REAL NOT NULL,
              status TEXT NOT NULL, email TEXT NOT NULL, filename TEXT NOT NULL,
              expected_bytes INTEGER NOT NULL, received_bytes INTEGER NOT NULL DEFAULT 0,
              options TEXT NOT NULL, client TEXT NOT NULL, error TEXT,
              progress INTEGER NOT NULL DEFAULT 0, mail_status TEXT NOT NULL DEFAULT 'pending',
              mail_attempts INTEGER NOT NULL DEFAULT 0, mail_updated REAL NOT NULL DEFAULT 0,
              expires REAL NOT NULL, bed_ready INTEGER NOT NULL DEFAULT 0
            );
            CREATE INDEX IF NOT EXISTS jobs_status_created ON jobs(status,created);
            CREATE INDEX IF NOT EXISTS jobs_client_created ON jobs(client,created);
            CREATE INDEX IF NOT EXISTS jobs_email_created ON jobs(email,created);
            CREATE TABLE IF NOT EXISTS admission_events (
              subject TEXT NOT NULL, created REAL NOT NULL, amount INTEGER NOT NULL
            );
            CREATE INDEX IF NOT EXISTS admission_subject_created ON admission_events(subject, created);
            CREATE TABLE IF NOT EXISTS service (key TEXT PRIMARY KEY, value TEXT NOT NULL);
            ''')
        # Serialize schema migrations across web, worker and mail processes.
        with self.connect(immediate=True) as c:
            if 'batch_id' not in {r['name'] for r in c.execute('PRAGMA table_info(jobs)')}:
                c.execute('ALTER TABLE jobs ADD COLUMN batch_id TEXT')
            c.execute('CREATE INDEX IF NOT EXISTS jobs_batch ON jobs(batch_id)')
            columns = {r['name'] for r in c.execute('PRAGMA table_info(jobs)')}
            for name in ('short_link_hash', 'outcome', 'stage'):
                if name not in columns: c.execute('ALTER TABLE jobs ADD COLUMN ' + name + ' TEXT')
            c.execute('CREATE UNIQUE INDEX IF NOT EXISTS jobs_short_link ON jobs(short_link_hash)')
            c.execute('CREATE TABLE IF NOT EXISTS batch_links (batch_id TEXT PRIMARY KEY, key_hash TEXT UNIQUE NOT NULL)')
            c.execute('CREATE TABLE IF NOT EXISTS saved_links (key_hash TEXT PRIMARY KEY, job_ids TEXT NOT NULL)')
            c.execute('CREATE TABLE IF NOT EXISTS report_links (key_hash TEXT PRIMARY KEY, job_id TEXT NOT NULL, file TEXT NOT NULL, expires INTEGER NOT NULL)')
            c.execute('CREATE INDEX IF NOT EXISTS report_links_job ON report_links(job_id)')
            c.execute('CREATE INDEX IF NOT EXISTS report_links_expires ON report_links(expires)')
            # SQLite can compare NEW.expires as a number against strftime's text
            # by storage class, causing even future deadlines to trigger cleanup.
            for trigger in ('report_links_cleanup', 'sublibrary_names_expiry'):
                existing = c.execute("SELECT sql FROM sqlite_master WHERE type='trigger' AND name=?",
                                     (trigger,)).fetchone()
                if existing and "NEW.expires<=strftime(" in existing['sql']:
                    c.execute(f'DROP TRIGGER {trigger}')
            c.execute("""CREATE TRIGGER IF NOT EXISTS report_links_cleanup AFTER UPDATE OF status,expires ON jobs
                WHEN NEW.status='expired' OR NEW.expires<=CAST(strftime('%s','now') AS INTEGER)
                BEGIN DELETE FROM report_links WHERE job_id=NEW.id; END""")
            c.execute("""CREATE TABLE IF NOT EXISTS sublibrary_names (
                       job_id TEXT NOT NULL, sample TEXT NOT NULL, revision INTEGER NOT NULL,
                       names TEXT NOT NULL, PRIMARY KEY (job_id, sample))""")
            c.execute("""CREATE TRIGGER IF NOT EXISTS sublibrary_names_expiry AFTER UPDATE OF expires,status ON jobs
                       WHEN NEW.status='expired' OR NEW.expires<=CAST(strftime('%s','now') AS INTEGER)
                       BEGIN DELETE FROM sublibrary_names WHERE job_id=NEW.id; END""")
            c.execute("""CREATE TRIGGER IF NOT EXISTS sublibrary_names_delete AFTER DELETE ON jobs
                       BEGIN DELETE FROM sublibrary_names WHERE job_id=OLD.id; END""")
            c.execute("UPDATE jobs SET outcome=status WHERE outcome IS NULL AND status IN ('succeeded','failed','cancelled')")
            # Preserve anonymous outcome counts when retention erases task metadata.
            c.execute("""CREATE TRIGGER IF NOT EXISTS jobs_outcome_update AFTER UPDATE OF status ON jobs
                WHEN NEW.status IN ('succeeded','failed','cancelled')
                BEGIN UPDATE jobs SET outcome=NEW.status WHERE id=NEW.id; END""")
            c.execute("""CREATE TRIGGER IF NOT EXISTS jobs_outcome_insert AFTER INSERT ON jobs
                WHEN NEW.status IN ('succeeded','failed','cancelled')
                BEGIN UPDATE jobs SET outcome=NEW.status WHERE id=NEW.id; END""")
        self.db.chmod(0o600)

    @contextmanager
    def connect(self, immediate=False):
        c=sqlite3.connect(self.db, timeout=15);c.row_factory=sqlite3.Row
        try:
            c.execute('PRAGMA busy_timeout=15000')
            if immediate: c.execute('BEGIN IMMEDIATE')
            yield c
            c.commit()
        except BaseException: c.rollback();raise
        finally: c.close()

    def get(self,job_id):
        with self.connect() as c:
            row=c.execute('SELECT * FROM jobs WHERE id=?',(job_id,)).fetchone()
            return dict(row) if row else None

    def update(self,job_id,**fields):
        allowed={'status','updated','error','progress','stage','received_bytes','mail_status','mail_attempts','mail_updated','bed_ready','expires','email','options','client','filename','expected_bytes'}
        if not fields.keys() <= allowed: raise ValueError('Invalid database column')
        fields['updated']=time.time()
        with self.connect() as c:
            c.execute('UPDATE jobs SET '+', '.join(k+'=?' for k in fields)+' WHERE id=?',(*fields.values(),job_id))

    def transition(self,job_id,old,new):
        with self.connect(immediate=True) as c:
            result=c.execute('UPDATE jobs SET status=?,updated=? WHERE id=? AND status=?',(new,time.time(),job_id,old))
            return result.rowcount==1

    def statistics(self):
        # Daily UTC aggregates only; retain no per-job timestamps in this response.
        with self.connect() as c:
            c.execute('BEGIN')  # Totals and history must describe the same snapshot.
            row = c.execute("""SELECT COUNT(*) AS total,
                COALESCE(SUM(status IN ('running','cancelling')),0) AS running,
                COALESCE(SUM(status='queued'),0) AS queued
                FROM jobs""").fetchone()
            days = c.execute("SELECT date(created,'unixepoch') AS day, COUNT(*) AS count FROM jobs GROUP BY day ORDER BY day").fetchall()
        cumulative = 0
        history = []
        for day in days:
            cumulative += day['count']
            history.append({'date': day['day'], 'total': cumulative})
        return {key: int(row[key]) for key in row.keys()} | {'history': history}

    def heartbeat(self):
        with self.connect() as c:
            c.execute("INSERT OR REPLACE INTO service VALUES ('worker_heartbeat',?)",(str(time.time()),))

    def worker_alive(self):
        with self.connect() as c:
            row=c.execute("SELECT value FROM service WHERE key='worker_heartbeat'").fetchone()
        return bool(row and time.time()-float(row[0])<90)
