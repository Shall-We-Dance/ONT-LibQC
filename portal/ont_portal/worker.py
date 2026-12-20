"""Trusted host dispatcher. Launches a fresh restricted container for every job.

The public web container has no Docker socket. Job containers have no network,
credentials, database, other jobs, or writable references.
"""
import argparse, multiprocessing, fcntl, json, math, resource, logging, os, re, shutil, signal, stat, subprocess, time, zipfile
from pathlib import Path
import yaml
from .limits import DEFAULTS, load_limits
from .worker_cpu import cpu_limits
from .worker_phases import PhasePool
from .schema import Options
from .report_files import REPORT_FILE_SUFFIXES
from .store import Store, TERMINAL
from .catalog import job_config, public_catalog
from .mappers import BWA_INDEX_KEYS, resolve_mapper, microc_bwa_mapper
from .star_resources import star_memory_bytes
from .progress import analysis_stage

LOG=logging.getLogger('ont-worker')
STOP=False

def command(args,**kwargs):return subprocess.run(args,check=True,**kwargs)

def remove_tree(path):
    path=Path(path)
    if path.is_symlink():path.unlink()
    elif path.exists():shutil.rmtree(path)

def valid_id(value):
    return isinstance(value,str) and re.fullmatch(r'[0-9a-f]{32}',value) is not None

def copy_uploads(source,dest,expected,bed):
    dest.mkdir(mode=0o700)
    directory=os.open(source,os.O_RDONLY|os.O_DIRECTORY|os.O_NOFOLLOW)
    try:
        for name,limit in [('input.upload',expected)]+([('regions.upload',4*1024**2)] if bed else []):
            fd=os.open(name,os.O_RDONLY|os.O_NOFOLLOW|os.O_NONBLOCK,dir_fd=directory)
            with os.fdopen(fd,'rb') as src:
                info=os.fstat(src.fileno())
                if not stat.S_ISREG(info.st_mode) or not 0<info.st_size<=limit:raise ValueError('Invalid uploaded file')
                if name=='input.upload' and info.st_size!=expected:raise ValueError('Incomplete upload')
                with (dest/name).open('xb') as out:
                    copied=0
                    while data:=src.read(1024**2):
                        copied+=len(data)
                        if copied>limit:raise ValueError('Upload changed during processing')
                        out.write(data)
    finally:os.close(directory)

def tree_size(path):
    total=0
    for directory,dirs,files in os.walk(path,followlinks=False):
        for name in files:
            p=Path(directory)/name
            try:total+=p.lstat().st_size
            except FileNotFoundError:pass
    return total

def check_reference_mounts(mounts, state, secrets_file):
    state = Path(state).resolve()
    secrets = Path(secrets_file).resolve()
    for directory in mounts.parents:
        if directory.is_relative_to(state) or state.is_relative_to(directory) or secrets.is_relative_to(directory):
            raise ValueError('Reference directory overlaps private service data')
    for source in mounts.exact.values():
        if not source.is_file() or source == secrets or source.is_relative_to(state):
            raise ValueError('Reference file is unavailable or overlaps private service data')

def publish_report(source,dest,max_bytes=DEFAULTS['max_report_bytes'],max_html_bytes=DEFAULTS['max_html_bytes']):
    """Treat the sandbox output as untrusted: no symlinks, devices or arbitrary files."""
    if source.is_symlink() or not source.is_dir(): raise ValueError('Report must be a real directory')
    total=0;files=[]
    for path in source.rglob('*'):
        info=path.lstat()
        if stat.S_ISDIR(info.st_mode):continue
        if path.relative_to(source).parts==('.snakemake_timestamp',) and stat.S_ISREG(info.st_mode):continue
        if not stat.S_ISREG(info.st_mode) or path.is_symlink() or path.suffix not in REPORT_FILE_SUFFIXES or any(p.startswith('.') for p in path.relative_to(source).parts):
            raise ValueError('Unsupported file in report: '+str(path.relative_to(source)))
        if re.search(r'\.(?:bam|bai|sam|cram|fastq|fq|paf)(?:\.|$)',path.name,re.I):raise ValueError('Intermediate in report')
        if path.suffix=='.html' and info.st_size>max_html_bytes:raise ValueError('Report page exceeds the display limit')
        total+=info.st_size;files.append(path)
        if total>max_bytes or len(files)>2000:raise ValueError('Report exceeds publication limits')
    if not (source/'index.html').is_file() or not files:raise ValueError('Report has no index')
    if dest.exists():raise ValueError('Report destination already exists')
    staging=dest.with_name(dest.name+'.publishing');remove_tree(staging);staging.mkdir(mode=0o700)
    try:
        for path in files:
            target=staging/path.relative_to(source);target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(path,target,follow_symlinks=False)
        with zipfile.ZipFile(staging/'report.zip','w',zipfile.ZIP_DEFLATED,compresslevel=3) as archive:
            for path in files:
                rel=path.relative_to(source)
                archive.write(staging/rel,'report/'+str(rel))
        staging.replace(dest)
    except BaseException:remove_tree(staging);raise

def limit_log_output(max_bytes):
    # This applies to the host Docker client only, not the daemon-created job.
    resource.setrlimit(resource.RLIMIT_FSIZE,(max_bytes,max_bytes))


def memory_bytes(value):
    match=re.fullmatch(r'([1-9][0-9]*)([kmg]?)',str(value).lower())
    if not match:raise ValueError('Use a positive byte count or k/m/g memory size')
    return int(match[1])*1024**({'':0,'k':1,'m':2,'g':3}[match[2]])


def available_memory():
    for line in Path('/proc/meminfo').read_text().splitlines():
        if line.startswith('MemAvailable:'):return int(line.split()[1])*1024
    return 0


def total_memory():
    for line in Path('/proc/meminfo').read_text().splitlines():
        if line.startswith('MemTotal:'):return int(line.split()[1])*1024
    return 0


def allocated_job_memory(jid):
    """Only credit anonymous RAM already charged to this job's cgroup.

    MemAvailable can include reclaimable file cache, so crediting memory.current
    would overstate free RAM. A not-yet-started container or unreadable cgroup
    gets no credit and retains its full reservation.
    """
    if not valid_id(jid):return 0
    try:
        result=subprocess.run(['docker','inspect','--format','{{.Id}} {{.State.Pid}}',
            'ont-qc-job-'+jid],check=True,capture_output=True,text=True,timeout=2)
        container,pid=result.stdout.strip().split()
        if not re.fullmatch(r'[0-9a-f]{64}',container) or not pid.isdigit() or int(pid)<=0:return 0
        for line in Path('/proc/'+pid+'/cgroup').read_text().splitlines():
            if not line.startswith('0::/'):continue
            relative=Path(line[4:])
            if '..' in relative.parts or not ({container,'docker-'+container+'.scope'}&set(relative.parts)):continue
            values=dict(line.split() for line in (Path('/sys/fs/cgroup')/relative/'memory.stat').read_text().splitlines())
            return max(0,int(values.get('anon',0)))
    except (OSError,ValueError,subprocess.SubprocessError):pass
    return 0


def memory_fits(reservations, budget, headroom):
    reserved = sum(reservations.values())
    if reserved + budget + headroom > total_memory():
        return False
    allocated = sum(min(cap, allocated_job_memory(jid)) for jid, cap in reservations.items() if cap)
    return available_memory() >= reserved - allocated + budget + headroom


class JobCancelled(Exception):
    pass


class Worker:
    def __init__(self,config):
        # Older deployments may have a flat memory limit above the new default cap.
        if not config.get('limits_file') and 'max_memory' not in config and 'memory' in config:
            config=dict(config,max_memory=config['memory'])
        config=load_limits(config)
        self.cfg=config; self.state=Path(config['state']);self.store=Store(self.state)
        for name in ('work','logs'):(self.state/name).mkdir(exist_ok=True,mode=0o700)
        self.catalog=json.loads(Path(config['catalog_file']).read_text());self.public=public_catalog(self.catalog)
        self.pipeline=Path(config['pipeline_dir']).resolve()
        if self.state.resolve()==self.pipeline or self.pipeline in self.state.resolve().parents:raise ValueError('Private runtime must be outside the workflow tree')
        self.image=config.get('runner_image','ont-qc-runner:1')
        self.cores, self.max_jobs, self.cpu_pool = cpu_limits(config)
        self.memory = config['memory']
        self.light_memory = memory_bytes(config['light_memory']) if config['light_memory'] is not None else None
        if self.light_memory and self.light_memory > memory_bytes(self.memory):
            raise ValueError('light_memory is larger than memory')
        if memory_bytes(config['max_memory'])<memory_bytes(self.memory):raise ValueError('max_memory is smaller than memory')
        self.timeout=int(config['timeout_seconds']);self.uid=os.getuid();self.gid=os.getgid()
        self.secret=json.loads(Path(config['secrets_file']).read_text())['signing_key']

    def docker_stop(self,jid):
        subprocess.run(['docker','rm','-f','ont-qc-job-'+jid],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,timeout=30)

    def memory_for(self, options):
        if getattr(options, 'mixed_references', None):
            # Alignments share the single portal_slot and run sequentially.
            return max(self.memory_for(choice) for choice in options.reference_options())
        required=memory_bytes(self.memory)
        ref=self.catalog['references'][options.reference]
        mapper=resolve_mapper(options.mapper,options.assay,ref)
        bwa= microc_bwa_mapper(mapper,ref) if options.assay=='microc' else mapper
        if bwa in BWA_INDEX_KEYS:
            prefix=ref[BWA_INDEX_KEYS[bwa]]
            parts=('.bwt','.sa','.pac') if bwa=='bwa-mem' else ('.bwt.2bit.64','.0123','.pac')
            index_size=sum(Path(prefix+suffix).stat().st_size for suffix in parts)
            reserve=768*1024**2 if bwa=='bwa-mem' else 3*1024**3
            required=max(required,math.ceil((index_size+reserve)/1024**3)*1024**3)
        if mapper=='minimap2':
            prefix=self.catalog['references'][options.reference].get('minimap2_index')
            if not prefix:raise ValueError('Minimap2 needs an administrator-prepared index')
            required=max(required,math.ceil((Path(prefix).stat().st_size+3*1024**3)/1024**3)*1024**3)
        if mapper=='starlong':
            required=max(required,star_memory_bytes(ref))
        if required>memory_bytes(self.cfg['max_memory']):
            raise ValueError('This reference index exceeds the online memory budget; run the pipeline locally')
        return required

    def claim(self, reservations=None):
        with self.store.connect(immediate=True) as c:
            active=c.execute("SELECT id,options FROM jobs WHERE status IN ('running','cancelling')").fetchall()
            if len(active)>=self.max_jobs:return None
            budgets = dict(reservations or {})
            for running in active:
                if running['id'] not in budgets:
                    try: cap = self.memory_for(Options.model_validate_json(running['options']).check_catalog(self.public))
                    except (ValueError, KeyError, OSError): cap = memory_bytes(self.cfg['max_memory'])
                    budgets[running['id']] = cap
            row=c.execute("SELECT * FROM jobs WHERE status='queued' ORDER BY created,rowid LIMIT 1").fetchone()
            if row and not valid_id(row['id']):
                c.execute('DELETE FROM jobs WHERE id=?',(row['id'],));row=None
            if row:
                try: budget=self.memory_for(Options.model_validate_json(row['options']).check_catalog(self.public))
                except (ValueError,KeyError,OSError): budget=memory_bytes(self.memory)
                initial = self.light_memory or budget
                if not memory_fits(budgets, initial, self.cfg['min_free_memory_bytes']):return None
                if shutil.disk_usage(self.state).free<self.cfg['min_free_bytes']+(len(active)+1)*self.cfg['max_work_bytes']:return None
                if tree_size(self.state/'reports')+2*(len(active)+1)*self.cfg['max_report_bytes']>self.cfg['max_report_total_bytes']:return None
                c.execute("UPDATE jobs SET status='running',updated=?,progress=5 WHERE id=?",(time.time(),row['id']))
        return dict(row, initial_memory=initial) if row else None

    def cleanup(self,jid):
        if not valid_id(jid):raise ValueError('Invalid task ID')
        for kind in ('uploads','work'):remove_tree(self.state/kind/jid)

    def maintain(self,skip=None):
        now=time.time();skip=set() if skip is None else {skip} if isinstance(skip,str) else set(skip)
        with self.store.connect() as c:
            c.execute('DELETE FROM admission_events WHERE created<=?',(now-86400,))
            rows=[dict(r) for r in c.execute('SELECT * FROM jobs WHERE status!=?',('expired',))]
            remote={r[0] for r in c.execute('SELECT id FROM remote_jobs')} if c.execute("SELECT 1 FROM sqlite_master WHERE name='remote_jobs'").fetchone() else set()
        for row in rows:
            jid=row['id'];status=row['status']
            if jid in skip or not valid_id(jid):continue
            if jid in remote and status in {'created','succeeded'}:continue  # Retain interrupted transfers and unacknowledged reports.
            if status=='cancelling':
                self.docker_stop(jid)
                # Wait until any upload handler has closed its file descriptor.
                if now-row['updated']<5:continue
                self.cleanup(jid);self.store.update(jid,status='cancelled',error=None)
            elif status in {'created','uploading','uploaded'} and now-row['created']>self.cfg.get('upload_hours',DEFAULTS['upload_hours'])*3600:
                self.store.update(jid,status='cancelling')
            elif status in TERMINAL and row['expires']<=now:
                self.cleanup(jid);remove_tree(self.state/'reports'/jid)
                (self.state/'logs'/(jid+'.log')).unlink(missing_ok=True)
                self.store.update(jid,status='expired',email='',options='{}',client='',filename='',expected_bytes=0,received_bytes=0,error=None,mail_status='expired',stage=None)
            elif status in {'succeeded','failed','cancelled'}:self.cleanup(jid)

    def recover(self):
        with self.store.connect() as c:
            rows=[dict(r) for r in c.execute("SELECT * FROM jobs WHERE status='running'")]
        for row in rows:
            if not valid_id(row['id']):continue
            self.docker_stop(row['id']);self.cleanup(row['id'])
            self.store.update(row['id'],status='failed',error='The service restarted while processing this task. Please submit the file again.')

    def check_job(self, jid, start):
        if STOP or self.store.get(jid)['status'] == 'cancelling':
            raise JobCancelled()
        if time.monotonic()-start > self.timeout:
            raise TimeoutError('The analysis exceeded the runtime limit. Use a smaller ONT file.')

    def run_container(self, jid, start, work, phase, launch, log, offset, assay):
        lower, upper = {'full':(0,100), 'prepare':(5,18), 'align':(18,65), 'report':(65,95)}[phase]
        if assay == 'scrna':
            stage = {'prepare': 'Validating input reads', 'align': 'Analyzing single-cell RNA libraries',
                     'report': 'Packaging single-cell report files', 'full': 'Running single-cell RNA QC'}[phase]
            self.store.update(jid, stage=stage, progress=max(5, lower))
        with subprocess.Popen(launch, stdout=log, stderr=subprocess.STDOUT,
                              preexec_fn=lambda:limit_log_output(self.cfg['max_log_bytes'])) as proc:
            try:
                while proc.poll() is None:
                    self.store.heartbeat()
                    self.check_job(jid, start)
                    size = os.fstat(log.fileno()).st_size
                    if (tree_size(work) > self.cfg['max_work_bytes'] or size > self.cfg['max_log_bytes']
                            or shutil.disk_usage(self.state).free < self.cfg['min_free_bytes']):
                        raise TimeoutError('The analysis exceeded the storage limit. Use a smaller ONT file.')
                    if assay != 'scrna':
                        with open(log.name, 'rb') as reader:
                            reader.seek(max(offset, size-32768))
                            tail = reader.read().decode('utf8','replace')
                        matches = re.findall(r'\d+ of \d+ steps \((\d+)%\)', tail)
                        fields = {'stage':analysis_stage(work, tail)}
                        if matches:
                            progress = lower + (upper-lower)*int(matches[-1])//100
                            fields['progress'] = max(5, min(95, progress))
                        self.store.update(jid, **fields)
                    time.sleep(3)
                return proc.returncode
            finally:
                if proc.poll() is None:
                    self.docker_stop(jid)
                    try: proc.wait(timeout=30)
                    except subprocess.TimeoutExpired: proc.kill()

    def process(self,row,cpu=None,channel=None):
        jid=row['id']; work=self.state/'work'/jid; start=time.monotonic()
        try:
            self.store.update(jid,stage='Validating input reads')
            options=Options.model_validate_json(row['options']).check_catalog(self.public)
            if not valid_id(jid) or not 0<row['expected_bytes']<=self.cfg['max_upload_bytes']:raise ValueError('Invalid task envelope')
            peak = self.memory_for(options)
            initial = row.get('initial_memory', self.light_memory if channel is not None else peak)
            phases = [('full', initial)]
            if channel is None and peak > initial:
                raise ValueError('The reference memory requirement changed after admission')
            if channel is not None:
                if peak + self.cfg['min_free_memory_bytes'] > total_memory():
                    raise ValueError('The reference requires more memory than this worker can allocate')
                phases = [('prepare', initial), ('align', peak), ('report', self.light_memory)]
            work.mkdir(mode=0o700,exist_ok=False)
            copy_uploads(self.state/'uploads'/jid,work/'incoming',row['expected_bytes'],options.custom_regions)
            cfg,mounts=job_config(options,self.catalog,work,self.cores)
            check_reference_mounts(mounts, self.state, self.cfg['secrets_file'])
            (work/'config.yaml').write_text(yaml.safe_dump(cfg,sort_keys=False))
            (work/'request.json').write_text(json.dumps({'compressed':row['filename'].lower().endswith('.gz'),
                'max_expanded_bytes':self.cfg['max_expanded_bytes'],'max_reads':self.cfg['max_reads'],
                'custom_regions':options.custom_regions,'cores':self.cores,'options':options.model_dump()}))
            args=['docker','run','--rm','--name','ont-qc-job-'+jid,'--network','none','--read-only',
                '--user',f'{self.uid}:{self.gid}','--cap-drop','ALL','--security-opt','no-new-privileges',
                '--pids-limit',str(self.cfg['pids_limit']),
                '--ulimit','nofile=1024:1024','--ulimit',f"fsize={self.cfg['max_file_bytes']}:{self.cfg['max_file_bytes']}",
                '--log-driver','none','--tmpfs',f"/tmp:rw,nosuid,nodev,size={self.cfg['tmp_bytes']}",
                '--env','USER=ont-qc','--env','LOGNAME=ont-qc','--env','OMP_NUM_THREADS=1','--env','OPENBLAS_NUM_THREADS=1','--env','MKL_NUM_THREADS=1',
                '--mount',f'type=bind,src={self.pipeline},dst=/app,readonly',
                '--mount',f'type=bind,src={work},dst=/job',*mounts.arguments()]
            logfile=self.state/'logs'/(jid+'.log')
            with logfile.open('wb') as log:
                for index, (phase, budget) in enumerate(phases):
                    if index:
                        stage = 'alignment and screening' if phase == 'align' else 'reporting'
                        self.store.update(jid, stage='Waiting for memory for '+stage)
                        channel.send(budget)
                        while not channel.poll(2):
                            self.check_job(jid, start)
                        cpu = channel.recv()
                    self.check_job(jid, start)
                    cpu_args = ['--cpus', str(self.cores)] if cpu is None else ['--cpuset-cpus', str(cpu)]
                    phase_args = ['--env', 'ONT_LIBQC_PHASE='+phase] if channel is not None else []
                    # Bind the upload only before any container has written to /job.
                    if index == 0:
                        phase_args += ['--mount',f'type=bind,src={work / "incoming"},dst=/input,readonly']
                    launch = args + cpu_args + ['--memory',str(budget),'--memory-swap',str(budget),
                                                *phase_args,self.image]
                    log.write(f'Portal phase {phase}: container memory {budget} bytes\n'.encode());log.flush()
                    offset = log.tell()
                    returncode = self.run_container(jid, start, work, phase, launch, log, offset, options.assay)
                    result_file=work/'result.json'
                    if result_file.is_symlink() or not result_file.is_file() or result_file.stat().st_size>16384:raise ValueError('Missing bounded job result')
                    result=json.loads(result_file.read_text())
                    if returncode or not result.get('ok') or (channel is not None and result.get('phase')!=phase):
                        error=result.get('error','The analysis failed. Contact the service operator.')
                        self.store.update(jid,status='failed',error=str(error)[:400]);return
            latest=self.store.get(jid)
            if latest['status']=='cancelling':self.store.update(jid,status='cancelled');return
            if tree_size(self.state/'reports')+2*tree_size(work/'report')>self.cfg['max_report_total_bytes']:
                raise TimeoutError('Report storage is full. Please retry later.')
            self.store.update(jid,stage='Publishing the report',progress=98)
            publish_report(work/'report',self.state/'reports'/jid,self.cfg['max_report_bytes'],self.cfg['max_html_bytes'])
            self.store.update(jid,status='succeeded',progress=100,error=None,expires=time.time()+self.cfg.get('retention_days',DEFAULTS['retention_days'])*86400)
        except JobCancelled:
            self.docker_stop(jid)
            self.store.update(jid,status='failed' if STOP else 'cancelled',
                              error='The service stopped during analysis. Please submit again.' if STOP else None)
        except (TimeoutError,ValueError) as exc:
            self.docker_stop(jid);self.store.update(jid,status='failed',error=str(exc))
        except Exception:
            LOG.exception('Job %s failed',jid)
            self.docker_stop(jid);self.store.update(jid,status='failed',error='The service could not complete this analysis. Please contact the operator with your task ID.')
        finally:
            self.cleanup(jid)

    def notify(self):
        from .notifications import notify
        notify(self.cfg,limit=1)

    def run(self):
        pool = PhasePool(self.cpu_pool)
        # Children must use the same effective limits as the supervisor that admitted them.
        child_config = dict(self.cfg, limits_file=None)
        self.recover();children={};context=multiprocessing.get_context('spawn');maintained=0
        try:
            while not STOP:
                self.store.heartbeat()
                for jid,proc in list(children.items()):
                    if proc.is_alive():continue
                    proc.join();del children[jid]
                    pool.release(jid)
                    row=self.store.get(jid)
                    if row and row['status'] in {'running','cancelling'}:
                        self.docker_stop(jid);self.cleanup(jid)
                        self.store.update(jid,status='cancelled' if row['status']=='cancelling' else 'failed',error='The analysis process stopped unexpectedly.')
                if time.monotonic()-maintained>10:
                    self.maintain(skip=children);self.notify();maintained=time.monotonic()
                pool.advance(lambda reservations, budget: memory_fits(reservations, budget, self.cfg['min_free_memory_bytes']))
                while len(children)<self.max_jobs and not STOP and not pool.waiting:
                    row=self.claim(pool.reserved)
                    if not row:break
                    jid = row['id']
                    parent = child = None
                    try:
                        if self.light_memory:
                            parent, child = context.Pipe()
                        cpu = pool.start(jid,row['initial_memory'],parent)
                        proc = context.Process(target=process_job, args=(child_config, row, cpu, child), daemon=True)
                        proc.start()
                    except (OSError, subprocess.SubprocessError):
                        pool.release(jid)
                        if parent is not None: parent.close()
                        LOG.warning('Dispatch will be retried', exc_info=True)
                        with self.store.connect(immediate=True) as db:
                            db.execute("UPDATE jobs SET status='queued',updated=?,progress=0 WHERE id=? AND status='running'",
                                       (time.time(), jid))
                        break
                    finally:
                        if child is not None: child.close()
                    children[jid] = proc
                if self.cpu_pool: self.cpu_pool.rebalance()
                time.sleep(2)
        finally:
            for proc in children.values():
                if proc.is_alive():proc.terminate()
            deadline=time.monotonic()+35
            for jid,proc in children.items():
                proc.join(timeout=max(0,deadline-time.monotonic()))
                if proc.is_alive():self.docker_stop(jid);proc.kill();proc.join();self.cleanup(jid)


def stop_worker(signum,frame):
    global STOP
    STOP=True


def process_job(config,row,cpu=None,channel=None):
    signal.signal(signal.SIGTERM,stop_worker);signal.signal(signal.SIGINT,stop_worker)
    Worker(config).process(row,cpu,channel)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--config',required=True);args=parser.parse_args()
    config=yaml.safe_load(Path(args.config).read_text())
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(levelname)s %(message)s')
    os.umask(0o077)
    worker=Worker(config)
    with (worker.state/'worker.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        signal.signal(signal.SIGTERM,stop_worker);signal.signal(signal.SIGINT,stop_worker)
        worker.run()

if __name__=='__main__':main()
