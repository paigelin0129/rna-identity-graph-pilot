const input = document.querySelector('#queryInput');
const button = document.querySelector('#searchButton');
const graphEl = document.querySelector('#graph');
let current = null;
let cy = null;
let pilotQueries = [];
let summaryGroups = {};

const esc = value => String(value ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
async function getJSON(url){ const response=await fetch(url); if(!response.ok) throw new Error(await response.text()); return response.json(); }

async function init(){
  pilotQueries = await getJSON('/api/pilot/queries');
  setupDropdown();
  input.value = pilotQueries[0]?.query_id || 'hsa-miR-21-5p';
  button.addEventListener('click',()=>runQuery(input.value));
  input.addEventListener('keydown',ev=>{ if(ev.key==='Enter'){ ev.preventDefault(); closeMenu(); runQuery(input.value); } });
  setupToolbar();
  await runQuery(input.value);
}

const wrap = document.querySelector('#queryDropdown');
const trigger = document.querySelector('#dropdownTrigger');
const menu = document.querySelector('#dropdownMenu');
const setOpen = open => { wrap.classList.toggle('open',open); menu.hidden=!open; trigger.setAttribute('aria-expanded',String(open)); };
const closeMenu = () => setOpen(false);

function renderPresetMenu(items, title='Pilot presets'){
  const header = title ? `<div class="dropdown-section">${esc(title)}</div>` : '';
  menu.innerHTML = header + items.map(q=>{
    const code = q.pilot_code ? `<span class="dropdown-code">${esc(q.pilot_code)}</span>` : '';
    const active = q.query_id === input.value.trim() ? ' active' : '';
    return `<button type="button" class="dropdown-item${active}" role="option" data-value="${esc(q.query_id)}">${code}<span>${esc(q.query_id)}</span></button>`;
  }).join('');
}

function setupDropdown(){
  renderPresetMenu(pilotQueries);
  trigger.addEventListener('click',()=>{
    if(menu.hidden){ renderPresetMenu(pilotQueries); setOpen(true); } else { setOpen(false); }
  });
  let timer = null;
  input.addEventListener('input',()=>{
    clearTimeout(timer);
    const q = input.value.trim();
    if(!q){ renderPresetMenu(pilotQueries); setOpen(true); return; }
    timer = setTimeout(async()=>{
      try{
        const hits = await getJSON(`/api/aliases/suggest?q=${encodeURIComponent(q)}&limit=18`);
        if(hits.length){
          renderPresetMenu(hits.map(h=>({query_id:h.alias_text})), 'Matching names & aliases');
          setOpen(true);
        } else {
          setOpen(false);
        }
      }catch{}
    }, 140);
  });
  menu.addEventListener('click',ev=>{
    const item=ev.target.closest('.dropdown-item'); if(!item) return;
    input.value=item.dataset.value; setOpen(false); runQuery(input.value);
  });
  document.addEventListener('click',ev=>{ if(!wrap.contains(ev.target)) setOpen(false); });
  document.addEventListener('keydown',ev=>{ if(ev.key==='Escape') setOpen(false); });
}

async function runQuery(rawId){
  const qid = (rawId ?? input.value).trim();
  if(!qid) return;
  input.value = qid;
  try{
    current=await getJSON(`/api/query/${encodeURIComponent(qid)}`);
  }catch(err){
    const box=document.querySelector('#warnings'); box.hidden=false;
    box.innerHTML=`<p>No matching RNA name, alias, or accession found for “${esc(qid)}”.</p>`;
    return;
  }
  const typeLabel = current.query.expected_rna_class ? `Expected type: ${current.query.expected_rna_class}` : 'Arbitrary alias lookup';
  document.querySelector('#testCase').textContent = current.query.pilot_code && current.query.pilot_code !== 'CUSTOM'
    ? `${current.query.pilot_code} · ${typeLabel}` : typeLabel;
  renderStatuses(); renderWarnings(); renderGraph(); renderEdges();
}

function renderStatuses(){
  document.querySelector('#statusCards').innerHTML=current.resolution_by_level.map(r=>`
    <article class="status-card"><h3>${esc(r.resolution_level)}</h3><div class="status-value">
    <span class="badge ${esc(r.resolution_status)}">${esc(r.resolution_status.replace(/_/g,' '))}</span><strong>${r.candidate_count}</strong></div>
    <small class="muted">${esc(r.match_type)}</small>
    ${r.summary?`<small class="status-summary">${esc(r.summary)}</small>`:''}</article>`).join('');
}

function renderWarnings(){
  const box=document.querySelector('#warnings'); box.hidden=!current.warnings.length;
  box.innerHTML=current.warnings.map(w=>`<p>${esc(w)}</p>`).join('');
}

/* ---------- Graph ---------- */

const TYPE_ORDER = ['name','entity','locus','family','class'];
const COLUMN_TITLES = {name:'Queried name', entity:'Entity · sequence', locus:'Locus · GRCh38', family:'Family', class:'Class'};
const COMPUTED = new Set(['exact_sequence_match','calculated_from_coordinates']);
const CURATED = new Set(['curated_query_class','curated_cross_reference','literature_supported','historical_record']);

function evidenceKind(edge){
  const types=(edge.evidence||[]).map(x=>x.evidence_type);
  if(types.length && types.every(t=>COMPUTED.has(t))) return 'computed';
  if(types.length && types.every(t=>CURATED.has(t))) return 'curated';
  return 'stated';
}

function formatInt(n){ return Number(n).toLocaleString('en-US'); }

function nodeLabel(n){
  if(n._summaryTitle) return n._summaryTitle;
  const d=n.details||{};
  if(n.node_type==='locus' && d.chromosome){
    let chr=String(d.chromosome);
    if(chr.length>12) chr=chr.slice(0,9)+'…';
    const strand=d.strand==='-'?'−':(d.strand||'');
    return `${chr}:${formatInt(d.start)}–${formatInt(d.end)} ${strand}`.trim();
  }
  const label=n.canonical_label||n.node_id;
  if(n.node_type==='family' && d.namespace==='Rfam' && d.accession && d.accession!==label) return `${label} · ${d.accession}`;
  return label.length>30 ? label.slice(0,28)+'…' : label;
}

function edgeLabel(e){
  if(e.edge_type==='derived_from' || e.edge_type==='subsequence_of'){
    const d=(e.evidence.find(x=>x.details&&x.details.fragment_start)||{}).details;
    if(d) return `${e.edge_type} · ${d.fragment_start}–${d.fragment_end}${d.cca_required==='yes'?' +CCA':''}`;
  }
  return e.edge_type;
}

function computeColumns(nodes, edges){
  const byId=Object.fromEntries(nodes.map(n=>[n.node_id,n]));
  const depth={}; nodes.forEach(n=>depth[n.node_id]=0);
  const sameType=edges.filter(e=>byId[e.from_node]&&byId[e.to_node]&&byId[e.from_node].node_type===byId[e.to_node].node_type&&e.edge_type!=='overlaps'&&e.edge_type!=='contains');
  for(let i=0;i<nodes.length;i++){
    let changed=false;
    sameType.forEach(e=>{ if(depth[e.to_node]<depth[e.from_node]+1){ depth[e.to_node]=depth[e.from_node]+1; changed=true; } });
    if(!changed) break;
  }
  const cols=[]; const key=n=>`${n.node_type}:${depth[n.node_id]}`;
  TYPE_ORDER.forEach(t=>{
    const depths=[...new Set(nodes.filter(n=>n.node_type===t).map(n=>depth[n.node_id]))].sort((a,b)=>a-b);
    depths.forEach(d=>cols.push(`${t}:${d}`));
  });
  return {cols:['name:0',...cols.filter(c=>!c.startsWith('name'))], key, depth};
}

function layout(nodes, edges, nameTargets){
  const {cols,key,depth}=computeColumns(nodes,edges);
  const columns=Object.fromEntries(cols.map(c=>[c,[]]));
  columns['name:0']=['__name__'];
  nodes.forEach(n=>columns[key(n)].push(n.node_id));
  const neighbors={};
  const link=(a,b)=>{ (neighbors[a]=neighbors[a]||[]).push(b); (neighbors[b]=neighbors[b]||[]).push(a); };
  edges.forEach(e=>link(e.from_node,e.to_node));
  nameTargets.forEach(t=>link('__name__',t));

  const rowGap=78, colGap=260, pos={};
  cols.forEach((c,ci)=>{
    const list=columns[c];
    if(ci>0){
      const score=id=>{ const ys=(neighbors[id]||[]).filter(x=>pos[x]).map(x=>pos[x].y); return ys.length?ys.reduce((a,b)=>a+b,0)/ys.length:1e6; };
      list.sort((a,b)=>score(a)-score(b));
    }
    list.forEach((id,i)=>{ pos[id]={x:ci*colGap, y:(i-(list.length-1)/2)*rowGap}; });
  });
  const maxRows=Math.max(...cols.map(c=>columns[c].length));
  return {pos, cols, columns, maxRows, colGap, rowGap, depth};
}

function cyStyle(){
  const typeColor={entity:'#60a5fa', locus:'#fb923c', family:'#c084fc', class:'#4ade80'};
  const candBg={entity:'#1d4ed8', locus:'#c25e10', family:'#7e22ce', class:'#15803d'};
  const s=[
    {selector:'node', style:{
      'shape':'round-rectangle','width':'label','height':50,'padding':'14px',
      'label':'data(label)','text-valign':'center','text-halign':'center',
      'font-family':'"Open Sans", ui-sans-serif, system-ui, -apple-system, sans-serif',
      'font-size':13,'font-weight':600,'color':'#f5efe8','line-height':1.35,
      'background-color':'#1e1813','border-width':1.5,'border-color':'#4d3724',
      'text-wrap':'wrap','shadow-blur':0,'shadow-opacity':0,'shadow-offset-x':0,'shadow-offset-y':0,
      'transition-property':'opacity, border-width, background-color, shadow-opacity, shadow-blur, underlay-opacity',
      'transition-duration':180,
    }},
    {selector:'node.locus', style:{'font-family':'"Geist Mono", ui-monospace, "SFMono-Regular", Menlo, monospace','font-size':11.5,'font-weight':500}},
    {selector:'node.name', style:{
      'shape':'round-rectangle','background-color':'#2b1c11','border-color':'#e07a24','border-width':2,
      'color':'#ffd8b4','font-size':13.5,'font-weight':700,'padding':'14px',
    }},
    {selector:'node.name.hovered', style:{
      'border-width':2.5,'border-color':'#fb923c',
      'shadow-blur':28,'shadow-color':'#e07a24','shadow-opacity':0.85,
      'underlay-color':'#e07a24','underlay-padding':10,'underlay-opacity':0.25,'underlay-shape':'round-rectangle',
    }},
    {selector:'node.colhead', style:{
      'shape':'rectangle','background-opacity':0,'border-width':0,'height':18,'padding':'0px',
      'font-size':11.5,'font-weight':700,'color':'#f08c36','text-transform':'uppercase','events':'no',
    }},
    {selector:'edge', style:{
      'curve-style':'bezier','width':1.6,'line-color':'#5c5047','target-arrow-color':'#5c5047',
      'target-arrow-shape':'triangle','arrow-scale':0.85,
      'label':'','font-size':11,'font-weight':600,'color':'#f5efe8',
      'text-background-color':'#1a1511','text-background-opacity':1,'text-background-padding':'3px','text-background-shape':'round-rectangle',
      'text-border-width':1,'text-border-color':'#4d3724','text-border-opacity':1,
      'transition-property':'opacity, width, line-color','transition-duration':180,
    }},
    {selector:'edge.show-label', style:{'label':'data(label)'}},
    {selector:'edge.computed', style:{'line-style':'dashed','line-dash-pattern':[7,5]}},
    {selector:'edge.curated', style:{'line-style':'dashed','line-dash-pattern':[2,4]}},
    {selector:'edge.located_at', style:{'line-color':'#b86522','target-arrow-color':'#b86522'}},
    {selector:'edge.member_of', style:{'line-color':'#8b4fd1','target-arrow-color':'#8b4fd1'}},
    {selector:'edge.derived_from', style:{'line-color':'#3b82f6','target-arrow-color':'#3b82f6','width':2.2}},
    {selector:'edge.contains', style:{'line-color':'#eab308','target-arrow-color':'#eab308','curve-style':'unbundled-bezier','control-point-distances':[-30],'control-point-weights':[0.5]}},
    {selector:'edge.overlaps', style:{'line-color':'#8a7f76','target-arrow-shape':'none','curve-style':'unbundled-bezier','control-point-distances':[-34],'control-point-weights':[0.5]}},
    {selector:'edge.subsequence_of', style:{'line-color':'#38bdf8','target-arrow-color':'#38bdf8','curve-style':'unbundled-bezier','control-point-distances':[30],'control-point-weights':[0.5]}},
    {selector:'edge.names', style:{'line-color':'#e07a24','target-arrow-color':'#e07a24','width':2,'line-style':'solid'}},
    {selector:'edge.skip', style:{'curve-style':'unbundled-bezier','control-point-distances':'data(arc)','control-point-weights':[0.5]}},
    {selector:'.faded', style:{'opacity':0.15}},
    {selector:'edge.hl', style:{'width':3,'z-index':10}},
  ];
  Object.keys(typeColor).forEach(t=>{
    const c=typeColor[t];
    s.push({selector:`node.${t}`, style:{'border-color':c,'background-color':'#1a1511'}});
    s.push({selector:`node.${t}.candidate`, style:{'background-color':candBg[t],'border-color':c,'color':'#ffffff','border-width':2}});
    s.push({selector:`node.${t}.selected`, style:{
      'underlay-color':c,'underlay-padding':7,'underlay-opacity':0.2,'underlay-shape':'round-rectangle',
      'shadow-blur':18,'shadow-color':c,'shadow-opacity':0.55,
    }});
    s.push({selector:`node.${t}.hovered`, style:{
      'border-width':2.5,'border-color':c,
      'shadow-blur':32,'shadow-color':c,'shadow-opacity':0.9,
      'underlay-color':c,'underlay-padding':10,'underlay-opacity':0.26,'underlay-shape':'round-rectangle',
    }});
  });
  s.push({selector:'node.context', style:{'background-color':'#140f0c','background-opacity':0.35,'color':'#b5a89c','border-style':'dashed','border-width':1.5}});
  s.push({selector:'node.ambiguous', style:{'border-width':3.5,'border-color':'#fbbf24','border-style':'double'}});
  return s;
}

function collapseLargeFanouts(rawNodes, rawEdges, candidateIds, nameTargets){
  summaryGroups = {};
  const byId = Object.fromEntries(rawNodes.map(n=>[n.node_id,n]));
  const entityCandidates = rawNodes.filter(n=>n.node_type==='entity'&&candidateIds.has(n.node_id));

  // Case 1: Descriptive query (e.g. T3' 5'-tRF-Gly-GCC) with > 10 candidate entities
  if(entityCandidates.length > 10){
    const keepIds = new Set(rawNodes.filter(n=>n.node_type!=='entity').map(n=>n.node_id));
    const sumId = '__summary_candidates__';
    const sumNode = {node_id:sumId, node_type:'entity', canonical_label:`${entityCandidates.length} matching entities`, _summaryTitle:`${entityCandidates.length} matching entities\nclick to inspect list`, details:{count:entityCandidates.length}, accessions:[], aliases:[]};
    summaryGroups[sumId] = {title:`${entityCandidates.length} matching candidate entities`, items:entityCandidates};
    const nodes = [sumNode, ...rawNodes.filter(n=>keepIds.has(n.node_id))];
    const edges = [];
    const seen = new Set();
    rawEdges.forEach(e=>{
      const f = byId[e.from_node]?.node_type==='entity' ? sumId : e.from_node;
      const t = byId[e.to_node]?.node_type==='entity' ? sumId : e.to_node;
      const k = `${f}|${e.edge_type}|${t}`;
      if(f!==t && !seen.has(k)){ seen.add(k); edges.push({...e, from_node:f, to_node:t}); }
    });
    return {nodes, edges, nameTargets:[sumId, ...nameTargets.filter(t=>keepIds.has(t))]};
  }

  // Case 2: Reverse derived_from products (e.g. T8 parent tRNA with many derived tRFs)
  const reverseProducts = rawEdges.filter(e=>e.edge_type==='derived_from'&&candidateIds.has(e.to_node)&&!candidateIds.has(e.from_node)).map(e=>e.from_node);
  const revUnique = [...new Set(reverseProducts)];
  if(revUnique.length > 8){
    const hideSet = new Set(revUnique);
    const sumId = '__summary_products__';
    const prodNodes = revUnique.map(id=>byId[id]).filter(Boolean);
    const sumNode = {node_id:sumId, node_type:'entity', canonical_label:`${prodNodes.length} derived tRFs`, _summaryTitle:`${prodNodes.length} derived fragments\nclick to inspect list`, details:{count:prodNodes.length}, accessions:[], aliases:[]};
    summaryGroups[sumId] = {title:`${prodNodes.length} derived fragments from this RNA`, items:prodNodes};
    const nodes = [sumNode, ...rawNodes.filter(n=>!hideSet.has(n.node_id))];
    const edges = [];
    const seen = new Set();
    rawEdges.forEach(e=>{
      if(hideSet.has(e.from_node) && e.edge_type!=='derived_from') return;
      const f = hideSet.has(e.from_node) ? sumId : e.from_node;
      const t = e.to_node;
      const k = `${f}|${e.edge_type}|${t}`;
      if(!seen.has(k)){ seen.add(k); edges.push({...e, from_node:f, to_node:t}); }
    });
    return {nodes, edges, nameTargets};
  }

  return {nodes:rawNodes, edges:rawEdges, nameTargets};
}

function renderGraph(){
  const candidates=current.candidates||[];
  const candidateIds=new Set(candidates.map(c=>c.node_id));
  const ambiguousLevels=new Set(current.resolution_by_level.filter(r=>r.resolution_status==='ambiguous').map(r=>r.resolution_level));
  const ambiguousIds=new Set(candidates.filter(c=>ambiguousLevels.has(c.resolution_level)).map(c=>c.node_id));

  const rawById=Object.fromEntries(current.nodes.map(n=>[n.node_id,n]));
  let rawTargets=candidates.filter(c=>c.direct_match&&rawById[c.node_id]).map(c=>c.node_id);
  if(!rawTargets.length) rawTargets=candidates.filter(c=>c.resolution_level==='entity'&&rawById[c.node_id]).map(c=>c.node_id);
  if(!rawTargets.length) rawTargets=candidates.filter(c=>rawById[c.node_id]).map(c=>c.node_id).slice(0,1);
  rawTargets=[...new Set(rawTargets)];

  const rawEdges=current.edges.filter(e=>rawById[e.from_node]&&rawById[e.to_node]);
  const collapsed = collapseLargeFanouts(current.nodes, rawEdges, candidateIds, rawTargets);
  const nodes = collapsed.nodes;
  const edges = collapsed.edges;
  const nameTargets = collapsed.nameTargets;
  const byId=Object.fromEntries(nodes.map(n=>[n.node_id,n]));

  const L=layout(nodes,edges,nameTargets);
  const colIndex={}; L.cols.forEach((c,i)=>L.columns[c].forEach(id=>colIndex[id]=i));

  const height=Math.max(460, Math.min(940, L.maxRows*L.rowGap+150));
  graphEl.style.height=`${height}px`;

  const els=[];
  const matchType=(current.resolution_by_level.find(r=>r.resolution_level==='entity')||{}).match_type;
  els.push({group:'nodes',data:{id:'__name__',label:`“${current.query.query_id}”\nqueried name`,kind:'name',matchType},position:L.pos['__name__'],classes:'name',grabbable:true});
  nodes.forEach(n=>{
    const isCand = candidateIds.has(n.node_id) || n.node_id==='__summary_candidates__';
    const cls=[n.node_type, isCand?'candidate':'context', ambiguousIds.has(n.node_id)?'ambiguous':''].join(' ');
    const sub=n._summaryTitle ? '' : (isCand?`${n.node_type} · primary`:`${n.node_type} · context`);
    const labelText = n._summaryTitle || `${nodeLabel(n)}\n${sub}`;
    els.push({group:'nodes',data:{id:n.node_id,label:labelText,kind:n.node_type},position:L.pos[n.node_id],classes:cls});
  });

  // Determine entity column labels cleanly (handles reverse derived_from products like M3)
  const candEntDepths = nodes.filter(n=>n.node_type==='entity'&&candidateIds.has(n.node_id)).map(n=>L.depth[n.node_id]);
  const primaryEntDepth = candEntDepths.length ? Math.max(...candEntDepths) : 0;

  const topY=Math.min(...Object.values(L.pos).map(p=>p.y))-56;
  L.cols.forEach((c,i)=>{
    const [type,depthStr]=c.split(':');
    const depthNum=Number(depthStr);
    let title=COLUMN_TITLES[type];
    if(type==='entity'){
      if(depthNum < primaryEntDepth) title='Derived product';
      else if(depthNum > primaryEntDepth) title='Source entity';
    } else if(depthNum>0){
      title=`${COLUMN_TITLES[type]} (parent)`;
    }
    els.push({group:'nodes',data:{id:`__head_${c}`,label:title},position:{x:i*L.colGap,y:topY},classes:'colhead',grabbable:false,selectable:false});
  });
  nameTargets.forEach(t=>els.push({group:'edges',data:{id:`name->${t}`,source:'__name__',target:t,label:matchType&&matchType!=='exact'?`name · ${matchType}`:'name'},classes:'names'}));
  edges.forEach(e=>{
    const span=Math.abs((colIndex[e.to_node]??0)-(colIndex[e.from_node]??0));
    const sameCol=span===0;
    const cls=[e.edge_type, evidenceKind(e), span>1?'skip':''].join(' ');
    const dy=(L.pos[e.to_node]?.y??0)-(L.pos[e.from_node]?.y??0);
    const arc=span>1 ? [ (dy>=0?-1:1)*(46+span*18) ] : [0];
    els.push({group:'edges',data:{id:`e${e.edge_id}`,source:e.from_node,target:e.to_node,label:edgeLabel(e),edge:e.edge_id,arc},classes:cls+(sameCol&&!['overlaps','contains','subsequence_of'].includes(e.edge_type)?' skip':'')});
  });

  if(!cy){
    cy=cytoscape({container:graphEl, style:cyStyle(), minZoom:0.25, maxZoom:2.5, wheelSensitivity:0.25, userPanningEnabled:true, boxSelectionEnabled:false, autoungrabify:true});
    bindGraphEvents();
  }
  cy.elements().remove();
  cy.resize();
  cy.add(els);
  cy.fit(cy.elements(), 36);
  if(cy.zoom()>1.15){ cy.zoom(1.15); cy.center(); }

  cy.nodes().style('opacity',0);
  cy.edges().style('opacity',0);
  cy.nodes().forEach(n=>{
    const ci=n.hasClass('colhead')?0:(n.id()==='__name__'?0:(colIndex[n.id()]??0));
    setTimeout(()=>n.animate({style:{opacity:1}},{duration:320,easing:'ease-out-cubic'}), 60+ci*90);
  });
  setTimeout(()=>cy.edges().animate({style:{opacity:1}},{duration:380}), 60+L.cols.length*90);
  setTimeout(()=>{ cy.elements().removeStyle('opacity'); }, 520+L.cols.length*90);

  const preferred=candidates.find(c=>c.resolution_level==='entity'&&c.direct_match) || candidates[0];
  const first=preferred&&byId[preferred.node_id] ? preferred.node_id : (nodes[0]&&nodes[0].node_id);
  if(first) selectNode(first);
}

function selectNode(id){
  if(summaryGroups[id]){
    cy.nodes().removeClass('selected'); cy.getElementById(id).addClass('selected');
    const grp = summaryGroups[id];
    const itemsHtml = grp.items.map(n=>`<div class="summary-item"><button type="button" class="summary-link" data-q="${esc(n.canonical_label||n.node_id)}">${esc(n.canonical_label||n.node_id)}</button><span class="cell-id">${esc(n.node_id)}</span></div>`).join('');
    document.querySelector('#nodeDetail').innerHTML=`<div class="node-type-chip entity">summary</div><h3>${esc(grp.title)}</h3><div class="summary-list">${itemsHtml}</div>`;
    document.querySelectorAll('.summary-link').forEach(btn=>btn.addEventListener('click',()=>runQuery(btn.dataset.q)));
    return;
  }
  const node=current.nodes.find(n=>n.node_id===id); if(!node) return;
  cy.nodes().removeClass('selected'); cy.getElementById(id).addClass('selected');
  showNode(node);
}

const tooltip=document.createElement('div'); tooltip.className='graph-tooltip'; tooltip.hidden=true;

function bindGraphEvents(){
  graphEl.parentElement.appendChild(tooltip);
  cy.on('tap','node',evt=>{ const id=evt.target.id(); if(id==='__name__'||evt.target.hasClass('colhead')) return; selectNode(id); });
  cy.on('mouseover','node',evt=>{
    const n=evt.target; if(n.hasClass('colhead')) return;
    const hood=n.closedNeighborhood();
    cy.elements().not(hood).not('.colhead').addClass('faded');
    n.addClass('hovered');
    hood.edges().addClass('hl');
    graphEl.style.cursor='pointer';
  });
  cy.on('mouseout','node',()=>{ cy.elements().removeClass('faded hl hovered'); graphEl.style.cursor=''; });
  cy.on('mouseover','edge',evt=>{
    const ed=evt.target; ed.addClass('hl');
    const e=current.edges.find(x=>x.edge_id===ed.data('edge'));
    const kind=e?evidenceKind(e):'';
    const kindText={stated:'Database-stated',computed:'Computed by pilot',curated:'Curated / literature'}[kind]||'Queried name';
    const ev=e ? e.evidence.map(x=>`<li><b>${esc(x.source_name)}</b><br><em>${esc(EVIDENCE_LABELS[x.evidence_type]||x.evidence_type)}</em></li>`).join('') : `<li>Name resolves to this node (${esc(ed.data('label'))}).</li>`;
    tooltip.innerHTML=`<div class="tt-head"><strong>${esc(ed.data('label'))}</strong><span class="tt-kind ${kind}">${kindText}</span></div><ul>${ev}</ul>`;
    tooltip.hidden=false;
  });
  cy.on('mousemove','edge',evt=>{
    const r=graphEl.getBoundingClientRect(); const p=evt.renderedPosition;
    tooltip.style.left=`${Math.min(p.x+16, r.width-300)}px`; tooltip.style.top=`${p.y+16}px`;
  });
  cy.on('mouseout','edge',evt=>{ evt.target.removeClass('hl'); tooltip.hidden=true; });
}

function setupToolbar(){
  document.querySelector('.graph-toolbar').addEventListener('click',ev=>{
    const btn=ev.target.closest('button'); if(!btn||!cy) return;
    const a=btn.dataset.action; const c={x:graphEl.clientWidth/2,y:graphEl.clientHeight/2};
    if(a==='zoom-in') cy.animate({zoom:{level:cy.zoom()*1.25,renderedPosition:c}},{duration:200});
    if(a==='zoom-out') cy.animate({zoom:{level:cy.zoom()/1.25,renderedPosition:c}},{duration:200});
  });
}

function showNode(node){
  const details=Object.entries(node.details||{}).map(([k,v])=>`<div class="kv"><dt>${esc(k.replace(/_/g,' '))}</dt><dd class="${k==='sequence_dna'?'sequence':''}">${esc(v)}</dd></div>`).join('');
  const accessions=(node.accessions||[]).map(a=>`${esc(a.namespace)}: ${esc(a.accession)}`).join('<br>')||'—';
  const aliases=(node.aliases||[]).slice(0,20).map(a=>{
    const meta=[a.match_type, a.link_evidence].filter(Boolean).join(' · ');
    return `${esc(a.alias_text)} <small>(${esc(meta)})</small>`;
  }).join('<br>')||'—';
  const isCandidate=(current.candidates||[]).some(c=>c.node_id===node.node_id);
  const role=isCandidate?'<span class="role candidate" title="Counted in the 4 resolution status cards">Primary result</span>':'<span class="role context" title="Shown to trace parent/source links">Context node</span>';
  document.querySelector('#nodeDetail').innerHTML=`<div class="node-type-chip ${esc(node.node_type)}">${esc(node.node_type)}</div><h3>${esc(node.canonical_label||node.node_id)}</h3>${role}<p class="muted node-id">${esc(node.node_id)}</p>${details}<div class="kv"><dt>Accessions</dt><dd>${accessions}</dd></div><div class="kv"><dt>Aliases</dt><dd>${aliases}</dd></div>`;
}

const EVIDENCE_LABELS = {
  database_record: 'Database stated',
  database_RNA_type: 'Database stated',
  database_cross_reference: 'Database stated',
  Rfam_family_type: 'Database stated',
  parsed_tRNA_name: 'Database stated',
  RNA_class: 'Database stated',
  exact_sequence_match: 'Exact sequence match',
  calculated_from_coordinates: 'Calculated from coordinates',
  literature_supported: 'Literature / Historical',
  historical_record: 'Literature / Historical',
};

function renderNodeCell(nodeId, byId){
  const n=byId[nodeId];
  if(!n) return `<span class="cell-id">${esc(nodeId)}</span>`;
  const title=nodeLabel(n);
  const shortId=nodeId.startsWith('ENT:') ? `${nodeId.slice(0,14)}…` : nodeId;
  return `<div class="cell-node"><span class="cell-dot ${esc(n.node_type)}" title="${esc(n.node_type)}"></span><div class="cell-node-text"><strong>${esc(title)}</strong><span class="cell-id" title="${esc(nodeId)}">${esc(shortId)}</span></div></div>`;
}

function renderEvidenceItem(x){
  const label=EVIDENCE_LABELS[x.evidence_type] || x.evidence_type.replace(/_/g,' ');
  const d=x.details||{};
  const tags=[];
  if(d.fragment_start && d.fragment_end) tags.push(`<span class="ev-tag pos">pos ${esc(d.fragment_start)}–${esc(d.fragment_end)}</span>`);
  if(d.cca_required==='yes') tags.push('<span class="ev-tag cca">+CCA</span>');
  if(d.db_parent_check){
    const checkLabel={agree:'GtRNAdb & MINTbase match', MINTmap_only_expected:'MINTmap only'}[d.db_parent_check] || d.db_parent_check.replace(/_/g,' ');
    tags.push(`<span class="ev-tag">${esc(checkLabel)}</span>`);
  }
  return `<div class="ev-item"><div class="ev-top"><span class="ev-src">${esc(x.source_name)}</span><span class="ev-type">${esc(label)}</span></div>${tags.length?`<div class="ev-tags">${tags.join('')}</div>`:''}</div>`;
}

function renderEdges(){
  const byId=Object.fromEntries(current.nodes.map(n=>[n.node_id,n]));
  const countEl=document.querySelector('#edgeCount');
  if(countEl) countEl.textContent=`${current.edges.length} relationship${current.edges.length===1?'':'s'}`;
  const tbody=document.querySelector('#edgeRows');
  tbody.innerHTML=current.edges.map(e=>{
    const kind=evidenceKind(e);
    const kindLabel={stated:'Database',computed:'Computed',curated:'Literature'}[kind]||'';
    const evHtml=e.evidence.map(renderEvidenceItem).join('');
    return `<tr class="edge-row" data-from="${esc(e.from_node)}" title="Click to select source node in graph"><td>${renderNodeCell(e.from_node,byId)}</td><td><div class="edge-cell"><span class="edge-pill ${esc(e.edge_type)}">${esc(e.edge_type)}</span><span class="prov-pill ${kind}">${kindLabel}</span></div></td><td>${renderNodeCell(e.to_node,byId)}</td><td><div class="ev-list">${evHtml}</div></td></tr>`;
  }).join('')||'<tr><td colspan="4" class="muted">No relationships to display.</td></tr>';
  tbody.querySelectorAll('.edge-row').forEach(row=>row.addEventListener('click',()=>{
    if(byId[row.dataset.from]) selectNode(row.dataset.from);
  }));
}

init().catch(error=>{ document.body.innerHTML=`<main><div class="warnings"><strong>Unable to load the application</strong><p>${esc(error.message)}</p></div></main>`; });
