[Portal guide](../README.md) / Deployment

# Deploy the portal

Run commands from the repository root as the deployment owner. Paths and domains below are examples; keep runtime files and secrets outside the source tree.

- [Install](#install)
- [Domain HTTPS and renewal](#domain-https-and-renewal)
- [Operations and migration](#operations-and-migration)
- [Separate frontend and compute hosts](#separate-frontend-and-compute-hosts)

## Install

You need Docker Engine and Compose, Python 3.11 or later with venv support, OpenSSL and systemd user services. The dispatcher runs as an ordinary user with Docker access; on a shared production server, give it a dedicated service account. Do not mount the Docker socket into the public web container.

Run the following from the repository root:

```bash
python3 -m venv /srv/ont-qc/venv
/srv/ont-qc/venv/bin/pip install -r portal/requirements.txt

docker build -f portal/deploy/Dockerfile.runner -t ont-qc-runner:1 .
docker build -f portal/deploy/Dockerfile.web -t ont-qc-web:1 .
```

Pick a runtime directory that the service account can write to, outside the source tree; `/srv/ont-qc` is an example. The runner image contains the pipeline's aligners, fastp, Pairtools, Snakemake, plotting tools, R and karyoploteR. If your deployment predates the Pairtools analysis, rebuild the runner image, update `runner_image` in the compute worker settings and restart the worker while it is idle.

Prepare or adopt [reference indexes](references.md), then initialize the deployment:

```bash
/srv/ont-qc/venv/bin/python portal/scripts/service.py init \
  --runtime /srv/ont-qc/runtime \
  --catalog /srv/ont-qc/references/common/catalog.admin.json \
  --public-url https://qc.example.org:8443 --port 8443 \
  --cert /path/to/fullchain.pem --key /path/to/privkey.pem

/srv/ont-qc/venv/bin/python portal/scripts/service.py up \
  --runtime /srv/ont-qc/runtime
loginctl enable-linger "$(id -un)"
```

Initialization creates a submission code in `runtime/secrets.json`; share it with the people you invite. To accept submissions from anyone, within the configured limits, add `--open-submissions`. Either way, a report can be opened only with its private link.

### Evaluation without a domain

Without a domain or certificate, use an HTTPS address with the server's IP, such as `https://192.0.2.10:8443`, and leave out `--cert` and `--key`. This creates a **self-signed certificate valid for 30 days**, meant for a first trial. Browsers will warn about it. Before you open the server to other people, install a certificate their browsers trust, so that nobody has to click through the warning. If a closed group has to use the self-signed certificate, give it to them through a channel you trust. Renewing or replacing certificates is up to you. After replacing one, run `service.py harden` to refresh the backend CA bundle, then recreate the web and edge containers.

### Network boundary

Only the Nginx edge container publishes a port. It handles TLS, limits requests and connections, and drops a request whose headers are not complete within 10 seconds. The web application sits on a separate internal Docker network with no published port, and the edge reaches it over verified TLS. The edge sets the forwarded client address itself, from the connection it sees. The backend trusts that header because only the edge and web containers are on this network, so keep other containers off it and do not publish the backend port. The proxy does not log reports, credentials or upload contents.

### Upgrade an existing deployment

Existing deployments can adopt the same layout without moving data or rebuilding references:

```bash
python portal/scripts/service.py harden --runtime /srv/ont-qc/runtime
docker compose -f /srv/ont-qc/runtime/compose.yaml up -d --force-recreate web edge
```

Before a source upgrade, build the new web image, and keep the existing signing key. `harden` keeps the configured web image, public port and bind address, writes `edge.conf` and a certificate trust bundle, and sets up the small `nginx:stable-alpine` container. Run it again whenever you change limits or certificates. Public TLS and the internal backend TLS use separate certificates; the internal one has a fixed DNS name that is verified even when the public address is an IP. Update the web container when no upload is in progress. Running analyses are not affected.

### Private network and address changes

For access through ZeroTier, point the domain's DNS record to the server's ZeroTier address and add `--bind <server-zerotier-ip>` when initializing. Use the domain in `--public-url`, with the chosen HTTPS port. Clients must be members of the ZeroTier network and able to reach that address. Binding to the ZeroTier address publishes the port on that interface only. Clients still need to trust the certificate.

To change an existing deployment's address, update `public_url` and `allowed_hosts` in both `web.yaml` and `worker.yaml`, update the host address in `compose.yaml` under `ports`, and install a certificate covering the new hostname. Leave `secrets.json` as it is so that existing private links keep working. Apply the change when no jobs are active, with `docker compose -f /srv/ont-qc/runtime/compose.yaml up -d --force-recreate web edge` and `systemctl --user restart ont-qc-portal-worker.service`. In existing task links, replace the old address with the new one and keep the path and the part after `#`.

HTTPS is enforced by `require_https` (default `true`). An old `secure_cookies` setting is read as `require_https`; the portal sets no cookies.

## Domain HTTPS and renewal

Install Certbot on the host and point the domain's A records at the frontend. Open inbound TCP 80 and 443. Port 80 is used only for ACME validation and for redirects to HTTPS. Behind the Cloudflare proxy, use **Full (strict)** and make sure no custom redirect or WAF rule applies to the HTTP ACME challenge paths. HTTP validation needs no Cloudflare API key.

Run as the deployment owner (not root), using the deployment's Python environment:

```bash
python portal/scripts/https.py prepare --runtime /srv/ont-qc/runtime \
  --domain example.org --alias www.example.org --cloudflare --legacy-port 8443
# Add --docker-sudo above only when this host requires sudo for Docker.
docker compose -f /srv/ont-qc/runtime/compose.yaml up -d --force-recreate web edge
python portal/scripts/https.py issue --runtime /srv/ont-qc/runtime
python portal/scripts/https.py renew-timer --runtime /srv/ont-qc/runtime
```

Once the certificate is issued, set `public_url: https://example.org` and add the domain to `allowed_hosts` in `web.yaml` and `frontend.yaml` (`worker.yaml` on a single host), then recreate web and edge. Keep `secrets.json` and `state/` so that private task links stay valid. With `--legacy-port`, the old IP port keeps its certificate and redirects to the domain; leave the option out for a new domain deployment. Leave out `--cloudflare` when the domain points straight at the server.

The Cloudflare option downloads Cloudflare's published IP ranges, trusts `CF-Connecting-IP` only from those networks and blocks direct access to the domain's application listener. Per-client limits still use the real client address. To update the trusted ranges, run `prepare` again and reload the edge. Certificate authorities can still reach HTTP validation. The portal sends `Cache-Control: no-store` on application and report responses, so do not add a Cloudflare Cache Everything rule for it.

Certificates, ACME credentials and logs live in the private runtime directory. The public web container gets only its internal backend TLS key. It never sees the public certificate's private key or the SMTP credentials. A user timer checks for renewal twice a day and reloads nginx after a successful renewal; it keeps running after logout and reboot if user lingering is enabled. To test renewal yourself:

```bash
certbot renew --dry-run --config-dir /srv/ont-qc/runtime/acme \
  --work-dir /srv/ont-qc/runtime/acme-work --logs-dir /srv/ont-qc/runtime/acme-logs
systemctl --user list-timers ont-libqc-certificate.timer
```

Keep TCP 80 open for HTTP validation, or switch renewal to a DNS challenge plugin if port 80 has to be closed. After moving to another host, update DNS and the runtime paths, and reinstall the timers so that they use the new paths.

## Operations and migration

```bash
python portal/scripts/service.py status --runtime /srv/ont-qc/runtime
journalctl --user -u ont-qc-portal-worker.service --since today
python portal/scripts/service.py down --runtime /srv/ont-qc/runtime
```

`down` stops the services and keeps the runtime data. The worker service and Docker's restart policy carry on after you log out. For the user service to start after a reboot, enable lingering and make sure Docker Engine starts at boot.

To migrate to another Linux host:

1. Copy the repository and prepare Docker/Python as above. Build the two images, or transfer them using `docker save` / `docker load` for compatible CPU architectures.
2. Copy or rebuild reference files and indexes. Run `adopt` with the paths on the new host. The source code holds no server-specific reference paths.
3. For a fresh service, run `service.py init` with the destination URL, runtime directory and certificates.
4. To keep existing reports, stop the old service, initialize the new host, then copy the old `state/` directory and the **original `secrets.json`** into the new runtime directory. Keep the service user's file ownership and the restrictive permissions. Existing private links work only with the original signing key. Keep the configuration files generated on the new host, because the old ones contain the old machine's paths. If the hostname changes, tell users to replace it in the links they have.
5. Start the destination services, verify `/healthz` and a small job, and then route users to the destination.

Back up private reports and the signing key only if your retention policy allows it. Encrypt such backups, restrict access to them and keep them out of source control. What you can freely copy between hosts is the source, the image definitions, the reference preparation script and the configuration templates.

## Separate frontend and compute hosts

A small frontend VM can serve the public HTTPS site and hold the uploads, the task database and the finished reports. The compute host keeps all references and runs the same dispatcher, with the same limits, for local and remote submissions. The frontend needs no references and no analysis image.

On the frontend, copy this source tree and the compute host's **public** reference catalog, prepare the Python venv, and load/build the web image. Initialize the service with a frontend-only configuration:

```bash
/srv/ont-qc/venv/bin/python portal/scripts/service.py init \
  --runtime /srv/ont-qc/runtime --catalog /srv/ont-qc/catalog.public.json \
  --public-url https://203.0.113.10:8443 --port 8443 --bind 0.0.0.0 \
  --frontend-only --open-submissions
/srv/ont-qc/venv/bin/python portal/scripts/service.py up --runtime /srv/ont-qc/runtime
```

The IP in the example is a placeholder. Leave out the certificate arguments only for a self-signed trial. In the cloud firewall, open TCP 8443 for the frontend instance only, and where you can, allow SSH only from the compute host and administrator networks. When no compute dispatcher is connected, the frontend refuses new submissions but keeps serving existing task pages and reports.

On the compute host, configure an existing trusted SSH alias for the frontend, then install a dedicated restricted transfer key and the bridge:

```bash
python portal/scripts/connect_frontend.py --frontend frontend-ssh-alias \
  --runtime /srv/ont-qc/runtime --remote-root /srv/ont-qc
systemctl --user link /srv/ont-qc/runtime/ont-qc-remote-bridge.service
systemctl --user daemon-reload
systemctl --user enable --now ont-qc-remote-bridge.service
```

Run the connector with the compute worker's venv. The remote root must contain `source/`, `venv/` and `runtime/`. The connector installs an SSH key that can run one fixed command only, with shell, PTY and forwarding disabled. Private keys stay on the compute host, and the public web container gets no SSH credentials. Enable user-service lingering on both hosts so that the bridge and the frontend's retention timer keep running after logout and reboot. Use one bridge per compute runtime. Ordinary code upgrades keep the signing keys and private report links.

Files move over encrypted SSH, and the transfer remembers how many bytes have arrived. An interrupted FASTQ or BED transfer resumes where it stopped, and the file joins the compute queue only when it is complete. Reports resume from the last byte received in the same way. The frontend checks the archive's paths, member types, sizes and report links, then publishes the whole report in one step, so a partial report is never reachable through a report link. If an acknowledgement is lost and a request is repeated, the analysis is not run again and the report is not published twice.

An SSH interruption does not stop an analysis that is already running on the compute host. The finished report stays there until the frontend confirms that it has its own copy on disk. The retention period starts when the frontend publishes the report. Reports waiting to be transferred count toward the queue and storage limits, so if the connection stays down and storage fills up, new analyses wait instead of filling the disk. On reconnection the two hosts also catch up on progress, cancellations and expired or deleted tasks. The frontend's own cleanup timer removes expired reports even when the compute host is offline.

After changing limits, update the limits file on both hosts, run `service.py harden` on each frontend and recreate its web and edge services. Restart the compute worker once running analyses have finished. If you only changed a batch or upload limit, you do not need to stop a running analysis.
