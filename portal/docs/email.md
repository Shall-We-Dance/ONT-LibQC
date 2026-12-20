[Portal guide](../README.md) / Email

# Email notifications

Email is optional. Without an address, users open their results with the private task link. Such submissions are never queued for mail and are not counted together under one quota for a blank address; the per-client and server-wide limits still apply. A lost task link cannot be recovered by email.

An address, if given, must be valid. A missing, null, empty or blank value is stored as an empty string. All files in a batch share one address, or none has one.

## Enable delivery

Email is sent only when an address is provided **and** SMTP is enabled.

1. Edit `runtime/smtp.yaml` with the SMTP host, port, sender and credentials. Set `enabled: true` and use `starttls` (usually port 587) or `ssl` (usually 465). Unencrypted SMTP is not supported, and certificate validation cannot be turned off.
2. Keep this file mode `0600` and out of Git. Never put real credentials in source files or command-line arguments.
3. Set `mail_enabled: true` in `runtime/web.yaml` and in `runtime/frontend.yaml` for a split deployment, or `runtime/worker.yaml` for a single host. Recreate the web container.
4. Install the notification timer on the frontend using the deployment's Python environment:

```bash
python portal/scripts/mail.py --runtime /srv/ont-qc/runtime
```

The timer runs every 30 seconds and may use at most 96 MB of memory. In a split deployment the frontend sends the mail, after it has received and published the report; the compute bridge turns email off for the tasks it imports. Turning email on later does not send messages for jobs created while it was off.

### Resend

Verify the sending domain in Resend first. A sending-only API key is sufficient.

| SMTP setting | Value |
| --- | --- |
| `host` | `smtp.resend.com` |
| `port` | `465` |
| `tls_mode` | `ssl` |
| `username` | `resend` |
| `password` | Your API key, stored only in the private runtime file |
| `provider` | `resend` |
| Sender | For example, `ONT-LibQC <reports@your-domain.org>` |

Turn off open and click tracking, because the messages contain private report links. Keep Resend's SPF and DKIM records in DNS.

Publish one DMARC TXT record at `_dmarc` in the sending domain, starting with `v=DMARC1; p=none;`. For `reports@example.org` the full name is `_dmarc.example.org`. `p=none` only monitors: it does not ask receivers to quarantine or reject mail. Move to a stricter policy once you have confirmed that all your legitimate senders pass authentication. DMARC is a DNS setting and does not go in `smtp.yaml`. See [Resend's DMARC guide](https://resend.com/docs/dashboard/domains/dmarc).

## One email per submission

The service waits until every file in the batch has finished (completed, failed, cancelled or expired) and the successful reports are published. Then it sends one summary with:

- Each file's status, assay, reference, availability date and private task link.
- **View all results** for a batch, or **Open report / View analysis** for a single file.
- A plain-text version and an HTML version with a small embedded logo. The message loads no remote images and has no sequencing files attached.

Each submission gets its own message, even when several use the same address. The batch is recorded when its files are reserved, so no message goes out for one file before the others have finished. Older tasks without batch information are still notified one by one, and a message that was already sent is not sent again.

Sample labels are escaped and long filenames wrap. Subjects and body text use the singular or plural to match the number of files, and subjects use a plain hyphen as separator. The private links open the task page, where the report can be viewed and downloaded.

## Retries and troubleshooting

A temporary failure is retried after five minutes, up to five attempts in all. A permanent rejection is not retried. A process lock makes sure only one sender runs at a time. With Resend, an idempotency key stops a retry from producing a duplicate within Resend's 24-hour window, and a delivery whose outcome is still unclear after 23 hours is not retried. With other SMTP providers, a duplicate cannot be ruled out after a connection failure.

All retries for a batch share one attempt counter and one idempotency key. The exact message, including its MIME boundaries, is stored in the database while retries are pending, so every attempt sends identical content. It is deleted after delivery or expiry.

A message accepted by the provider may still not reach the inbox. To investigate, check `mail_status` in the private task database and the service journal:

```bash
journalctl --user -u ont-libqc-mail.service
```

The logs contain no recipients, links or credentials. Deleting a report asks for a second confirmation. Once a report is deleted or has expired it cannot be viewed or downloaded, and the task page says whether it was deleted by hand or removed at the end of retention.

## Sender logos

The logo inside a message is not the sender picture that a mail app shows next to it. Resend cannot set that picture through SMTP.

- Apple Mail uses [Apple Branded Mail verification](https://resend.com/blog/apple-branded-mail).
- Gmail uses [BIMI with a supported mark certificate](https://knowledge.workspace.google.com/admin/security/set-up-bimi).
- `/static/brand-logo.png` and `/static/mail-logo.svg` are provided for these setups. Publishing the files, or adding DMARC, is not enough on its own to make a verified logo appear.
