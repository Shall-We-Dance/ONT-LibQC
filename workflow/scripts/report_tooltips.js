
(() => {
  const tip = document.createElement('div');
  tip.id = 'metric-tooltip'; tip.setAttribute('role', 'tooltip'); tip.hidden = true;
  document.body.appendChild(tip);
  let active = null;
  function hide() {
    if (active) active.removeAttribute('aria-describedby');
    active = null; tip.hidden = true;
  }
  function show(target) {
    hide(); active = target;
    tip.textContent = target.dataset.tip;
    tip.hidden = false; tip.style.left = '8px'; tip.style.top = '8px';
    target.setAttribute('aria-describedby', tip.id);
    const r = target.getBoundingClientRect(), t = tip.getBoundingClientRect();
    const w = document.documentElement.clientWidth, h = window.innerHeight;
    const left = Math.max(8, Math.min(r.left, w - t.width - 8));
    const below = r.bottom + 8;
    const top = below + t.height <= h - 8 ? below : Math.max(8, r.top - t.height - 8);
    tip.style.left = left + 'px'; tip.style.top = Math.min(top, Math.max(8, h - t.height - 8)) + 'px';
  }
  document.addEventListener('mouseover', e => { const t = e.target.closest('.metric-tip'); if (t && t !== active) show(t); });
  document.addEventListener('mouseout', e => { if (active && active.contains(e.target) && !active.contains(e.relatedTarget)) hide(); });
  document.addEventListener('focusin', e => { if (e.target.matches('.metric-tip')) show(e.target); });
  document.addEventListener('focusout', e => { if (e.target.matches('.metric-tip')) hide(); });
  document.addEventListener('click', e => { const t = e.target.closest('.metric-tip'); if (t) show(t); else hide(); });
  document.addEventListener('keydown', e => { if (e.key === 'Escape') hide(); });
  window.addEventListener('scroll', hide, true); window.addEventListener('resize', hide);
})();

(() => {
  // Mark the section being read in the navigation bar.
  const nav = document.querySelector('.report-nav');
  if (!nav || !('IntersectionObserver' in window)) return;
  const links = new Map();
  for (const link of nav.querySelectorAll('a[href^="#"]')) {
    const target = document.getElementById(link.getAttribute('href').slice(1));
    if (target) links.set(target, link);
  }
  if (!links.size) return;
  const visible = new Set();
  let current = null;
  function mark() {
    // The section nearest the top of the window among those on screen.
    let best = null;
    for (const section of visible) {
      if (!best || section.getBoundingClientRect().top < best.getBoundingClientRect().top) best = section;
    }
    const link = best ? links.get(best) : null;
    if (link === current) return;
    if (current) current.removeAttribute('aria-current');
    current = link;
    if (!link) return;
    link.setAttribute('aria-current', 'true');
    if (nav.scrollWidth > nav.clientWidth) {
      nav.scrollTo({left: link.offsetLeft - nav.offsetLeft - nav.clientWidth / 2 + link.offsetWidth / 2, behavior: 'auto'});
    }
  }
  const observer = new IntersectionObserver(entries => {
    for (const entry of entries) entry.isIntersecting ? visible.add(entry.target) : visible.delete(entry.target);
    mark();
  }, {rootMargin: '-90px 0px 0px 0px'});
  for (const section of links.keys()) observer.observe(section);
})();
