[Portal guide](../README.md) / Security and limits

# Security and resource limits

- [Private report access](#private-report-access)
- [Resource limits](#resource-limits)
- [Retention and deletion](#retention-and-deletion)
- [Submission data restriction](#submission-data-restriction)

## Isolation

```mermaid
flowchart LR
    U[User browser] -->|HTTPS upload / private task link| W[Web container]
    W --> Q[(SQLite queue)]
    Q --> D[Host dispatcher]
    D --> C[Fresh container for one task]
    R[Approved reference files] -->|Read only| C
    C --> O[Validated report files]
    O -->|Read only| W
```

The public web container has no pipeline tools, no reference mounts, no Docker socket and no access to the compute work directory. It writes incoming uploads and task metadata and reads published reports; nothing else. The dispatcher checks the stored options again, makes its own copy of each uploaded file (regular files only; symlinks are not followed) and starts a new container for that job.

Every compute container has its own working directory, no network, a read-only root filesystem, no Linux capabilities, `no-new-privileges`, and limits on CPU, memory, processes and file size. It sees that job's input, the workflow source and the approved reference directories, mounted read-only. The task database, signing key, email addresses, SMTP credentials and other users' files are not in it. The dispatcher on the host is trusted and has Docker access, so container isolation does not protect against a compromised dispatcher or host.

FASTQ and gzip files are validated inside the isolated container: four-line records, IDs, matching sequence and quality lengths, allowed characters, duplicate IDs, expanded size and read count. BED files are reduced to their coordinate columns and checked against the chosen assembly. Every configuration field comes from a fixed list with fixed ranges, so a user cannot send YAML, regular expressions, shell commands, paths or URLs of their own.

## Private report access

Each new task or batch gets a 128-bit secret, carried as 22 characters after the `#` in its link. The browser sends it in a protected POST body and receives the task authorization in return; the database stores only a SHA-256 hash for lookup. Because the secret sits after the `#`, it never appears in an HTTP path, query string or referrer. Older task and batch links keep their format and work as before. The task authorization travels in an Authorization header. The application uses no authentication cookies and no localStorage or sessionStorage.

Once a task is authorized, its response includes report and download links that last until the report expires. A sample report link also allows editing that sample's sublibrary display names. When an authorized report page is served, the links to its figures and downloads are renewed. A report link is limited to one job: it cannot read task metadata, cancel a job or delete a report, and every request checks whether the report has been deleted or has expired. Opening a page with a missing or expired report link shows instructions for going back to the full private task link.

Report links carry their access key in the URL. Access logs are therefore switched off, and any proxy you add must leave query strings out of its logs. Responses also send no-referrer and no-store headers. Links inside a downloaded ZIP are ordinary relative links.

Report pages are served with a sandbox Content Security Policy: they get no same-origin privileges and cannot connect to other sites, but figure links can open in sandboxed tabs. Application pages use separate scripts and a stricter CSP.

Public portal pages, including the example index, allow Cloudflare Web Analytics if you enable it at the proxy; its beacons go to the same-origin `/cdn-cgi/rum` endpoint. The application itself embeds no analytics script. Private task pages and full reports, the example reports included, keep their restrictive policies and send `Cache-Control: no-store, no-transform`, which stops the proxy from injecting the script. This keeps sample names in report paths out of analytics and avoids cross-origin errors inside the report sandbox.

Submissions go through CSRF and origin checks, size limits, queue limits and daily quotas per address and per client. SQLite writes use transactions and parameterized queries.

## Resource limits

Both services read the operator's settings from one private file, `runtime/limits.yaml`. In a new deployment it contains the common upload, queue, storage and compute settings. HTTP, temporary-filesystem and logging settings that are not in the file take the defaults in [limits.py](../ont_portal/limits.py); add them to `limits.yaml` to change them. Older full configuration files still work. The table lists the defaults for a new deployment. You can change any of them, and the public server may use different values.

| Setting | Default |
| --- | --- |
| FASTQ upload | 50 MB per file (50,000,000 bytes) |
| Files per batch | 16, reserved together in one transaction |
| Expanded FASTQ | 250 MB / 250,000 reads |
| BED upload | 4 MiB / 100,000 regions |
| Concurrent compute jobs | 2 across local and remote submissions; rules remain serial within each job |
| Ordinary job resources | 2 CPUs / 8 GiB during preparation and reporting / 12 GiB during alignment and screening / 128 processes |
| Large BWA-MEM2 / Minimap2 indexes | Index-aware memory budget, capped at 20 GiB |
| Web service | 0.5 CPU / 256 MiB RAM |
| Public edge | 0.25 CPU / 64 MiB RAM; at least 1,024 connections including upstream connections |
| Dispatcher service | 0.5 CPU / 512 MiB RAM |
| Runtime per job | 2 hours |
| Work files per job | 4 GiB monitored total / 1 GiB hard per-file limit |
| Job temporary filesystem | 512 MiB |
| Pending or running tasks | 32 globally; 16 per client address and, when provided, per email |
| Incoming reservations | 2 GB, including optional BED reservations |
| Minimum free disk | 10 GiB, plus the work allowance before starting a job |
| Free host memory before a job | Its budget plus other active reservations and 2 GiB |
| Submissions per client / optional email | 128 per 24 hours, including later deleted tasks |
| API requests / uploads in flight | 16 / 10 globally; 8 / 1 per client |
| Read-only resource requests in flight | 128 globally; 64 per client |
| Read-only resource rate | 1,200/min per client, burst 240; 6,000/min globally, burst 480 |
| HTTP request rate | 360/min per client, burst 120; 1,200/min globally, burst 160 |
| New submission requests at edge | 6/min per IP, burst 4; each batch can contain 16 files |
| Incomplete request headers | 10 seconds at edge |
| Upload request / idle timeout | 10 minutes / 20 seconds |
| Unfinished batch upload expiry | 3 hours after creation |
| Report size | 100 MiB per bundle; HTML pages at most 4 MiB |
| Total published report storage | 2 GiB |
| Administrator log | 10 MiB hard file-size limit per job |
| Report retention | 180 days after completion |

A batch is accepted whole or not at all; a rejected batch creates no jobs. The browser uploads files one after another, waits and retries when all upload slots are busy, restores every batch link after a refresh, and checks active tasks every 10 seconds (30 seconds in a hidden tab). It checks finished tasks every 20 minutes to refresh their report links, and opening an expired link from the task page renews it straight away. When polling is rate limited, the browser waits for the time given in `Retry-After` plus a random delay. A submission is never retried automatically, because sending it twice could create two jobs.

Only one dispatcher runs at a time (it holds an exclusive lock), and it starts at most two isolated jobs at once. Before it starts a task, it checks the global task count and reserves memory, work disk and report storage for that task in one transaction. If any of them is short, it waits. Each job's container enforces its CPU, RAM, swap and process limits.

With `light_memory` set, each job runs as three containers, one after another. Preparation and reporting get `light_memory` (8 GiB). Alignment and reference screening get at least `memory` (12 GiB), and more, up to `max_memory`, when the index of the selected mapper needs it. The dispatcher waits for one container to exit before it reserves memory and a CPU for the next. The job's files stay in the same private work directory throughout.

For example, on a 31 GiB worker with 4 GiB reserved for the system and three CPU slots, three 8 GiB phases fit at once, or two 12 GiB phases. A running job that is moving to its next phase goes ahead of new submissions. While a job waits between phases it keeps its job slot and its working files, but its memory and CPUs are free.

To turn this on in an existing deployment, set `memory: 12g` and `light_memory: 8g` and restart the worker while it is idle. A worker deployed on its own can set `light_memory` in `worker.yaml`; the shared limits file wins if both set it. Without `light_memory`, or with `light_memory: null`, each job runs in a single container.

For files above the online limits, the UI links to [ONT-LibQC on GitHub](https://github.com/Shall-We-Dance/ONT-LibQC). `pipeline_url` in the same limits file controls this link.

### Change limits

To change upload or batch limits later, edit `runtime/limits.yaml` (not the frontend code), then regenerate the edge configuration with `service.py harden`. For example:

```yaml
max_upload_bytes: 50000000
max_files: 16
max_pending_per_client: 16
max_pending: 32
max_jobs_per_day: 128
max_concurrent_jobs: 2
max_concurrent_uploads: 10
max_uploads_per_client: 1
cores: 2
memory: 12g
light_memory: 8g
max_memory: 20g
```

`max_files` can be 1 to 64. Keep `max_pending_per_client`, `max_pending` and `max_jobs_per_day` at least as large as `max_files`, and set `max_reserved_bytes` high enough for the queue you expect. A larger batch does not mean more analyses at once: `max_concurrent_jobs` sets how many analyses run together, `max_concurrent_uploads` how many uploads the server takes at once, and `max_uploads_per_client` how many of those one client can use. The gzip expansion and read-count limits are separate settings. Apply changes when no tasks are active, by recreating the web container and restarting the worker:

```bash
docker compose -f /srv/ont-qc/runtime/compose.yaml up -d --force-recreate web edge
systemctl --user restart ont-qc-portal-worker.service
```

On a four-vCPU host, set `shared_cpus: [1, 2, 3]` and `max_concurrent_jobs: 3` to keep CPU 0 for the service. Every running job has one CPU to itself. The dispatcher lends the CPUs that are left over to the running containers, so a single job can use all three, and takes them back as new jobs start. Jobs beyond the pool size wait in the queue, and the worker checks memory and disk before it starts one. If `shared_cpus` is empty, `cores` sets the CPU quota per job.

CPU, memory, process count and per-file size are hard limits enforced by the container. The total size of a work directory is only checked at intervals, so add a filesystem or project quota if you need a strict cap on disk use.

These rate limits keep one client from crowding out the others. They do not replace network-level traffic filtering or DDoS protection. To keep expensive analyses for invited users, use a submission code. Run one Uvicorn process and one dispatcher per runtime, because the HTTP concurrency and request-rate limits are counted in memory, per process. For IPv6, application quotas apply to the /64 network, so rotating addresses within it does not get around them. The edge enforces its own global request and connection limits before anything reaches the application. The hardened web container allows at most 1,024 open file descriptors, which caps the cost of open connections.

Submission quotas are stored in SQLite, so deleting a report or restarting the service does not reset them. The counters are pseudonymous and are kept for only 24 hours.

## Retention and deletion

When a job ends, whether it succeeded, failed or was cancelled, its uploaded reads and working directory are deleted. What remains is the report of a successful job and a size-limited administrator log. Report downloads contain no BAM, SAM, FASTQ or other alignment intermediates. Expired reports and logs are removed automatically, and the task record kept afterwards has no email address, original filename, configuration or client identifier. Users can delete a report earlier from its task page. If the service is interrupted, the running task is marked failed and queued tasks are still there after the restart. An interrupted upload can be cancelled and submitted again.

## References

Security design references: [OWASP denial of service](https://cheatsheetseries.owasp.org/cheatsheets/Denial_of_Service_Cheat_Sheet.html), [Nginx request limits](https://nginx.org/en/docs/http/ngx_http_limit_req_module.html), [OWASP file uploads](https://cheatsheetseries.owasp.org/cheatsheets/File_Upload_Cheat_Sheet.html), [OWASP CSRF prevention](https://cheatsheetseries.owasp.org/cheatsheets/Cross-Site_Request_Forgery_Prevention_Cheat_Sheet.html), [Docker service controls](https://docs.docker.com/reference/compose-file/services/).

## Submission data restriction

Do not send the public portal human patient data, even if de-identified, or any other sensitive or identifiable personal data. This covers FASTQ files, custom BED files, filenames and sample names. Users tick a separate data acknowledgment for every submission. In the API, `POST /api/jobs` and each file entry in `POST /api/batches` must include the JSON boolean `data_policy_acknowledged: true` as well as `consent: true`. A request where it is missing, false or not a boolean is rejected before any job is created, so older clients need updating. The acknowledgment records what the user declared; the server does not inspect the uploaded data.

The manifest of the public example inputs includes download checksums. Before a report is published, its file types, sizes, index sets, links and paths are checked. Private task and report links are authenticated with HMAC, which is also used to pseudonymize the identifiers behind rate limits.

## Public service statistics

`GET /api/statistics` returns whole-number totals of running, queued, submitted, completed, failed, cancelled and earlier archived jobs, and nothing else: no job identifiers, filenames, samples, email or IP addresses, reference choices, timestamps or private links. When a job's private metadata is removed, its outcome is kept only as a count. Older expired jobs whose outcome is no longer known are counted as earlier archived jobs.
