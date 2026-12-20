(() => {
  const labels = new Map();
  const scopes = new Map();
  for (const cell of document.querySelectorAll('.pair-table td.scope-name')) {
    const id = cell.dataset.scopeId;
    const name = cell.textContent;
    if (name === '—' || name === id || name === cell.dataset.original) continue;
    labels.set(id, name);
    scopes.set(id, id);
    scopes.set(cell.dataset.original, id);
  }
  function addLabel(element, id) {
    if (!labels.has(id)) return;
    const label = document.createElement('span');
    label.className = 'scope-display-name';
    label.textContent = ' · ' + labels.get(id);
    const count = element.querySelector('small, .mixture-count, strong');
    element.insertBefore(label, count && count.parentNode === element ? count : null);
  }
  for (const button of document.querySelectorAll('.profile-comparison-legend button[data-scope]')) {
    addLabel(button, button.dataset.scope);
    if (labels.has(button.dataset.scope)) button.setAttribute('aria-label', 'Highlight ' + button.textContent.trim());
  }
  for (const summary of document.querySelectorAll('details.profile-detail[data-scope] > summary')) {
    addLabel(summary, summary.parentElement.dataset.scope);
  }
  for (const select of document.querySelectorAll('.sr-length-head select')) {
    const plots = select.closest('article').querySelectorAll('.sr-length-plot p');
    for (const option of Array.from(select.options).slice(1)) {
      const id = scopes.get(option.textContent);
      if (!labels.has(id)) continue;
      const original = option.textContent;
      option.textContent += ' · ' + labels.get(id);
      const caption = plots[option.index];
      caption.textContent = option.textContent + caption.textContent.slice(original.length);
    }
  }
  // Every place a sublibrary is named, including the one-row-per-library layouts used for many sublibraries.
  const labelElements = ['table:not(.pair-table) [data-library-id]', '.rna-table td:first-child', '.sr-lengths article h4', '.scope-card h3', '.table-scroll th', '.rna-composition-card thead th', '.rna-composition-card tbody th', '.rna-profile-panels figcaption', '.mixture-label',
    '.sr-bar-name', '.traffic-table-scroll tbody th',
    '.sc-report main th', '.sc-report #chemistry h4', '.sc-report main details > summary', '.sc-report main [data-scope-label]'];
  for (const el of document.querySelectorAll(labelElements.join(', '))) {
    const text = Array.from(el.childNodes).filter(n => n.nodeType === Node.TEXT_NODE).map(n => n.textContent).join('').trim();
    const name = el.closest('.sc-report') ? (el.dataset.scopeLabel || text.replace(/^Physical library · /, '')) : text;
    addLabel(el, el.dataset.libraryId || scopes.get(name) || scopes.get(name.split(' · ')[0]));
  }
})();
