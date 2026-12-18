(() => {
  const libraries = JSON.parse(document.currentScript.dataset.libraries);
  const byName = new Map();
  for (const entry of libraries) {
    const name = entry[1];
    if (name) byName.set(name, byName.has(name) ? null : entry);
  }
  for (const entry of libraries) byName.set(entry[0], entry);
  for (const cell of document.querySelectorAll('table th, table td:first-child')) {
    const entry = byName.get(cell.textContent.trim());
    if (!entry) continue;
    const [id, , color] = entry;
    cell.dataset.libraryId = id;
    if (cell.querySelector('.rna-key, .library-key') || cell.closest('.qc-matrix, .region-matrix')) continue;
    const key = document.createElement('i');
    key.className = 'library-key';
    key.setAttribute('aria-hidden', 'true');
    key.style.backgroundColor = color;
    cell.prepend(key);
  }
})();
