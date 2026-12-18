
(()=>{
 const root=document.currentScript.closest('.profile-comparison');
 if(!root)return;
 const buttons=[...root.querySelectorAll('.profile-comparison-legend button[data-scope]')];
 const traces=[...root.querySelectorAll('.profile-size-chart [data-scope]')];
 const chart = root.querySelector('.profile-size-chart');
 const axis = chart.querySelector('.profile-size-axis');
 const cursor = chart.querySelector('.profile-size-cursor');
 const label = cursor.querySelector('span');
 const scaleBp = Number(axis.dataset.scaleBp);
 const logSpan = Number(axis.dataset.logSpan);
 const lines = [...chart.querySelectorAll('polyline[data-scope]')];
 // Dense plots reveal the selected peak without crossing leader lines.
 const dense = lines.length > 6;
 if (dense) chart.classList.add('many-traces');
 const markers = lines.map(line => {
  const dot = document.createElement('i');
  dot.className = 'profile-size-dot';
  dot.dataset.scope = line.dataset.scope;
  dot.style.backgroundColor = line.getAttribute('stroke');
  cursor.append(dot);
  return {dot, points: line.points};
 });

 // Interpolate the drawn segment in SVG coordinates on the nonlinear size axis.
 function traceY(points, x) {
  let low = 0, high = points.length - 1;
  if (high < 0 || x < points[0].x || x > points[high].x) return null;
  while (low < high) {
   const mid = Math.floor((low + high) / 2);
   if (points[mid].x < x) low = mid + 1;
   else high = mid;
  }
  const right = points[low];
  if (low === 0 || x === right.x) return right.y;
  const left = points[low - 1];
  return left.y + (right.y - left.y) * (x - left.x) / (right.x - left.x);
 }

 function hideSize() {
  cursor.hidden = true;
 }

 chart.addEventListener('pointermove', event => {
  const plot = axis.getBoundingClientRect();
  const {clientX, clientY} = event;
  if (event.pointerType === 'touch' || !plot.width || !plot.height || clientX < plot.left || clientX > plot.right ||
      clientY < plot.top || clientY > plot.bottom) {
   hideSize();
   return;
  }
  const fraction = (clientX - plot.left) / plot.width;
  const bp = Math.round(scaleBp * Math.expm1(fraction * logSpan));
  const frame = chart.getBoundingClientRect();
  const bounds = axis.getBBox();
  const x = bounds.x + fraction * bounds.width;
  for (const {dot, points} of markers) {
   const y = traceY(points, x);
   dot.hidden = y === null;
   if (y !== null) dot.style.top = (y - bounds.y) / bounds.height * 100 + '%';
  }
  cursor.style.left = (clientX - frame.left) / frame.width * 100 + '%';
  cursor.style.top = (plot.top - frame.top) / frame.height * 100 + '%';
  cursor.style.height = plot.height / frame.height * 100 + '%';
  cursor.style.setProperty('--pointer-y', (clientY - plot.top) / plot.height * 100 + '%');
  cursor.classList.toggle('align-left', fraction > 0.5);
  label.textContent = bp.toLocaleString('en-US') + ' bp';
  cursor.hidden = false;
 });
 chart.addEventListener('pointerleave', hideSize);
 window.addEventListener('scroll', hideSize, true);
 window.addEventListener('resize', hideSize);

 let pinned=null, pointerType=null;
 function show(scope){
  if (dense) chart.classList.toggle("has-selection", !!scope);
  for(const node of [...buttons,...traces])node.classList.toggle('is-dimmed',!!scope&&node.dataset.scope!==scope);
  for(const b of buttons){
   b.setAttribute('aria-pressed',String(b.dataset.scope===pinned));
   b.classList.toggle('is-highlighted',b.dataset.scope===scope);
  }
 }
 for(const b of buttons){
  b.addEventListener('pointerenter',e=>{if(e.pointerType!=='touch'&&matchMedia('(hover:hover)').matches){pinned=null;show(b.dataset.scope)}});
  b.addEventListener('pointerleave',e=>{if(e.pointerType!=='touch'&&matchMedia('(hover:hover)').matches){pinned=null;show(null)}});
  b.addEventListener('focus',()=>{if(b.matches(':focus-visible'))show(b.dataset.scope)});
  b.addEventListener('blur',()=>show(pinned));
  b.addEventListener('pointerdown',e=>{pointerType=e.pointerType});
  b.addEventListener('keydown',()=>{pointerType=null});
  b.addEventListener('click',e=>{
   const touch=pointerType==='touch'||e.pointerType==='touch'||(e.detail>0&&matchMedia('(hover:none)').matches);
   pointerType=null;
   if(touch){pinned=pinned===b.dataset.scope?null:b.dataset.scope;show(pinned)}
   else{pinned=null;show(b.dataset.scope)}
  });
 }
 for(const line of lines){
  line.addEventListener('pointerenter',e=>{if(e.pointerType!=='touch'&&matchMedia('(hover:hover)').matches){pinned=null;show(line.dataset.scope)}});
  line.addEventListener('pointerleave',e=>{if(e.pointerType!=='touch'&&matchMedia('(hover:hover)').matches){pinned=null;show(null)}});
 }
 function reset(){pinned=null;pointerType=null;show(null);hideSize()}
 root.addEventListener('pointerleave',e=>{if(e.pointerType!=='touch'&&matchMedia('(hover:hover)').matches)reset()});
 root.addEventListener('pointercancel',reset);
 document.addEventListener('keydown',e=>{if(e.key==='Escape')reset()});
 document.addEventListener('pointerdown',e=>{if(!root.contains(e.target))reset()});
 window.addEventListener('blur',reset);
 document.addEventListener('visibilitychange',()=>{if(document.hidden)reset()});
})();
