"""Render the home navigation on portal pages, including the hosted example list."""
from fastapi.responses import HTMLResponse


def with_navigation(static, page, active=None):
    home = (static / 'index.html').read_text()
    start = home.index('<header class="topbar portal-topbar">')
    header = home[start:home.index('</header>', start) + len('</header>')]
    header = header.replace(' id="new-nav"', '')
    if active:
        link = f'href="{active}"'
        header = header.replace(link, link + ' aria-current="page"', 1)
    # Keep the offline example bundle self-contained.
    if '<header class="topbar">' in page:
        start = page.index('<header class="topbar">')
        end = page.index('</header>', start) + len('</header>')
        page = page[:start] + '<!-- navigation -->' + page[end:]
        page = page.replace('</head>', '<link rel="stylesheet" href="/static/style.css"></head>', 1)
    return page.replace('<!-- navigation -->', header, 1).replace(
        '</head>', '<script src="/static/server-status.js?v=2" defer></script></head>', 1)


def document(static, filename, active=None):
    return HTMLResponse(with_navigation(static, (static / filename).read_text(), active))
