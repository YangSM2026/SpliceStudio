
'use strict';
const $=s=>document.getElementById(s), all=selector=>[...document.querySelectorAll(selector)];
const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const num=x=>Number(x).toLocaleString('en-US');
const examples=JSON.parse($('examples').textContent),pptBlank=JSON.parse($('template').textContent);
const paths={
 lock:'M5 10H19V21H5Z M8 10V7a4 4 0 0 1 8 0v3 M12 15v2',
 plus:'M5 12H19 M12 5V19',down:'m6 9 6 6 6-6',left:'m15 6-6 6 6 6',next:'m9 6 6 6-6 6',
 search:'M17 10a7 7 0 1 0-14 0a7 7 0 1 0 14 0 M15 15l6 6',sort:'M4 7h15l-4-4 M20 17H5l4 4',
 download:'M12 3v12m-5-5 5 5 5-5 M4 15v5h16v-5',upload:'M12 16V3m-5 5 5-5 5 5 M4 15v5h16v-5',
 x:'m6 6 12 12M6 18 18 6',external:'M9 5H5v14h14v-4 M13 4h7v7 M10 14 20 4',
 info:'M21 12a9 9 0 1 1-18 0a9 9 0 1 1 18 0 M12 11v5 M12 7v.5',
 book:'M12 6Q8 3 2 5V19Q8 17 12 20Q16 17 22 19V5Q16 3 12 6V20',
 scan:'M4 3v18M20 3v18 M4 6h16M4 18h16M4 12h16 M9 6v6M15 12v6',
 stack:'m3 7 9-4 9 4-9 4-9-4 M3 12l9 4 9-4 M3 17l9 4 9-4'
};
const icon=i=>`<svg class="ico" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.85" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="${paths[i]}"/></svg>`;
all('[data-icon]').forEach(n=>n.outerHTML=icon(n.dataset.icon));
const classes={'Core change':'core',Weaker:'weak',Stronger:'gain','Small shift':'low',Reference:'ref','REF mismatch':'mismatch',Review:'other',Unscored:'other',Imported:'gain'};
const label=(r)=>`<span class="badge ${classes[r.status]}"><span class="flag"></span>${r.status}</span>`;
const href=(url,label,cls='out')=>`<a class="${cls}" href="${url}" target="_blank" rel="noopener noreferrer">${esc(label)} ${icon('external')}</a>`;
const signed=x=>x==null?'':x<0?'−'+(-x):'+'+x;
const offsetText=r=>r.offset!=null?signed(r.offset):r.changes>1?r.changes+' changes':'';
const siteName=r=>r.site?`${r.site} ${offsetText(r)}`:'Imported only';
const byId=(r)=>r.ch==='17'&&r.gene==='GH1'&&r.ref==='C'&&r.alt==='T'&&r.verified?({63918016:'15970',63918012:'15975'}[r.pos]):null;
const table=(heads,rows)=>`<div class="seqOuter"><table><thead><tr>${heads.map(h=>`<th>${esc(h)}</th>`).join('')}</tr></thead><tbody>${rows.map(a=>`<tr>${a.map(v=>`<td>${esc(v)}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
const count=(a,field)=>a.reduce((x,r)=>(x[r[field]]=(x[r[field]]||0)+1,x),Object.create(null));
let results,worker,selected,visible=[],page=0,order=0,tab='screen',mode='vcf',preview=false,timer;
const pageSize=50;
function toast(message){
  $('toast').textContent=message;$('toast').hidden=false;clearTimeout(timer);
  timer=setTimeout(()=>$('toast').hidden=true,8500);
}
function diagram(r){
  const mobile=window.innerWidth<600, W=mobile?380:800,H=mobile?137:144;
  const [start,n]=visibleExons(r,mobile?5:7);
  const space=(W-80)/n,bw=Math.min(mobile?56:96,space*.60),mid=j=>40+space*(j+.5),y=88;
  const center=mid(r.exon-start),edge=center+(r.side?-1:1)*bw/2;
  const txt=(x,y,s,color='#556683',size=13,weight=500)=>`<text x="${x}" y="${y}" fill="${color}" font-weight="${weight}" font-size="${size}" text-anchor="middle">${s}</text>`;
  let elements=`<path d="M29 ${y}H${W-29}" stroke="#a2abc4" stroke-width="2"/>`;
  elements+=txt(15,y+5,start===1?'5′':'…')+txt(W-15,y+5,start+n>r.exons?'3′':'…');
  for(let j=0;j<n-1;j++){
    const x1=mid(j)+bw/2-4,x2=mid(j+1)-bw/2+4,hot=start+j===r.exon-r.side;
    const arc=hot?'#7a6bda':'#b1bcd3';
    elements+=`<path d="M${x1} ${y-14} C${x1+8} 32 ${x2-8} 32 ${x2} ${y-14}" fill="none" stroke="${arc}" stroke-width="1.9"/>`;
    elements+=`<path d="M${(x1+x2)/2-3} ${y-4}l5 4-5 4" fill="none" stroke="#8997b2" stroke-width="1.8" stroke-linecap="round"/>`;
  }
  for(let i=0;i<n;i++){
    const x=mid(i),k=i+start,focus=k===r.exon;
    elements+=`<rect x="${x-bw/2}" y="${y-17}" width="${bw}" height="34" rx="5" fill="${focus?'#5846bf':'#d8d5f6'}"/>`;
    elements+=txt(x,y+5,(mobile?'E':'Exon ')+k,focus?'#ffffff':'#433e78',mobile?12:14,620);
  }
  let pin=siteName(r).trim();
  const px=Math.max(56,Math.min(W-56,edge)),pw=Math.max(71,pin.length*6.6+18);
  elements+=`<path d="M${edge} 32V111" stroke="#de6026" stroke-width="2.2" stroke-dasharray="4 2"/><circle cx="${edge}" cy="${y}" r="5.5" fill="#e9652a" stroke="white" stroke-width="2"/><rect x="${px-pw/2}" width="${pw}" y="3" height="26" rx="7" fill="#ffe9dd"/>`;
  elements+=txt(px,20,esc(pin),'#a23c11',12.5,650);
  elements+=txt(center,129,num(r.len)+' bp','#5143ac',12,600);
  return `<svg role="img" aria-label="${esc(r.gene)} exon ${r.exon} ${r.site} in transcript order" class="diagram" viewBox="0 0 ${W} ${H}">${elements}</svg>`;
}
function sequence(r){
  const len=r.seq.length,query=results.mode==='vcf'?'ALT':'FASTA';
  let cells=`<i class="ruler" style="grid-column:${r.pre+2}"></i>`;
  for(const [row,name] of ['Offset','REF',query].entries()){
    cells+=`<span class="rowlabel">${name}</span>`;
    for(let j=0;j<len;j++){
      const changed=r.altSeq&&r.seq[j]!==r.altSeq[j],core=j===r.core||j===r.core+1;
      const cls=!row?(changed?'poshot':''):'base '+(changed&&row===2?'changed':core?'corebase':'');
      const base=!row?offsetLabel(j-r.pre):row===1?r.seq[j]:r.altSeq?.[j]||'–';
      cells+=`<span title="Genomic position ${num(r.strand==='+'?r.lo+j:r.hi-j)}" class="${cls}">${base}</span>`;
    }
  }
  return `<div class="seqOuter"><div class="seqgrid ${len>10?'long':''}" style="grid-template-columns:50px repeat(${r.pre},1fr) 4px repeat(${len-r.pre},1fr)">${cells}</div></div>`;
}
function evidence(r){
  let text='';
  const block=(symbol,title,p)=>`<div><h3>${icon(symbol)}${title}</h3><p>${p}</p></div>`;
  const id=byId(r);
  if(id){
    text+=block('book','Published evidence',`For <b>GH1 c.291+${id==='15970'?1:5}G&gt;A</b>, ClinVar submissions describe experimental evidence of exon 3 skipping. This evidence comes from prior reports. ${href('https://www.ncbi.nlm.nih.gov/clinvar/variation/'+id+'/','ClinVar '+id)}`);
  }else if(r.id)text+=block('book','Source record',`The input identifies this allele as ${href('https://www.ncbi.nlm.nih.gov/clinvar/variation/'+r.id+'/','ClinVar '+r.id)}. Check the record for current evidence and review status.`);
  if(r.spliceAI?.length){
    for(const x of r.spliceAI){
      text+=block('stack','Imported SpliceAI',`<b>${esc(x.gene)} · ${x.event} ${x.max.toFixed(2)}</b> at genomic offset ${x.distance} bp. Source is the VCF INFO field.`)+
        table(['Event','Δ score','Offset (bp)'],['Acceptor gain','Acceptor loss','Donor gain','Donor loss'].map((n,i)=>[n,x.ds[i],x.dp[i]]));
    }
  }else if(results.mode==='vcf')text+=block('stack','SpliceAI','No matching SpliceAI annotation was supplied. The local score uses a separate sequence matrix.');
  if(results.rna&&r.intron){
    const reads=x=>x==null?'no matching row':num(x)+' unique reads';
    text+=block('scan','RNA junctions from STAR',`Annotated junction ${r.intron.map(num).join('–')} · ${reads(r.reads)}.<br>${r.bypass?'Exon '+r.exon+' bypass '+r.bypass.map(num).join('–')+' · '+reads(r.skipReads)+'.<br>':''}Counts are not allele-specific. A missing row does not establish zero expression.`);
  }
  return text?`<section class="panel evidence">${text}</section>`:'';
}
function renderDetail(){
  const r=selected;
  $('ppt').disabled=!r?.seq;
  if(!r){$('detail').innerHTML=`<div class="panel empty"><h2>${results.rows.length?'No matching junctions':'No junction rows'}</h2><p>${results.rows.length?'Adjust the filters or search term.':'Check the run summary for records outside the indexed regions.'}</p></div>`;return}
  const head=`<div class="detailhead"><div><div class="flex"><h2 class="gene">${esc(r.gene)}</h2>${r.tx?href('https://www.ncbi.nlm.nih.gov/nuccore/'+encodeURIComponent(r.tx),r.tx,'tx'):''}${label(r)}</div>
   <p>${esc(shortLocus(r))}${r.strand?' &nbsp; · &nbsp; '+(r.strand==='-'?'Reverse (−)':'Forward (+)')+' strand':''}</p></div>
   <div class="flex"><button class="square" aria-label="Previous result" id="backSite" ${r===visible[0]?'disabled':''}>${icon('left')}</button><button class="square" aria-label="Next result" id="nextSite" ${r===visible.at(-1)?'disabled':''}>${icon('next')}</button></div></div>`;
  let inside='',cards='';
  if(r.seq){
    inside=`<div class="map"><div class="flex mapHead"><h3>Exon map</h3><div class="legend"><span class="key active">Selected exon</span><span class="key change">Splice site</span></div></div>
    ${diagram(r)}<div class="mapBottom micro"><span>Exon ${r.exon} of ${r.exons} &nbsp; · &nbsp; ${r.site} site</span><span>5′ → 3′ transcript order &nbsp; · &nbsp; Schematic</span></div></div>
    <div class="context"><div class="flex mapHead"><h3>Sequence context</h3><span class="micro">Transcript strand &nbsp; · &nbsp; ${r.seq.length} bases</span></div>
    ${sequence(r)}<p>${esc(r.note|| (r.strand==='-'?'The genomic sequence is reverse complemented. ':'')+'Purple marks the splice core. The vertical line marks the exon boundary.')}</p></div>`;
    const interpret={'Core change':'The two-base splice core changes. This can alter recognition of the annotated site.',Weaker:'The query is a weaker match to the annotated splice signal.',Stronger:'The query is a stronger match. The effect on RNA remains uncertain.','Small shift':'The absolute change is below 2 bits. A splicing effect is still possible.',Reference:'This complete motif matches the reference sequence.'};
    const scenario=r.frame?`If exon ${r.exon} were skipped, the loss of ${r.cds} coding bases would ${r.frame==='In frame'?'preserve':'shift'} the reading frame.`:
       (r.internal?'The coding frame is uncertain for this exon.':'This is a terminal exon. A simple internal exon skip does not apply.');
    cards=`<div class="grid2"><section class="panel card ${classes[r.status]}"><div class="flex"><h3>Local score change</h3><button class="plain explain" aria-label="Scoring details">${icon('info')}</button></div>
    <div class="numberline"><div class="big">${deltaLabel(r.delta)}${r.delta!=null?' <small>bits</small>':''}</div>${r.delta!=null?`<span class="micro">${fmtBits(r.refBits)} → ${fmtBits(r.altBits)}</span>`:''}</div>
    <p>${interpret[r.status]||'A numerical score is unavailable for this row.'}</p></section>
    <section class="panel card ${classes[r.status]}"><div class="flex"><h3>${r.site} core</h3><span class="micro">${r.side?'−2 / −1':'+1 / +2'}</span></div>
    <div class="numberline"><div class="dinuc">${r.refCore} <i>→</i> <span>${r.altCore||'—'}</span></div>${r.altCore?`<span class="micro">${r.coreChanged?'Changed':'Unchanged'}</span>`:''}</div>
    <p>${r.status==='Reference'||r.delta==null?'Reference intron spans chr'+r.ch+':'+r.intron.map(num).join('–')+' in GRCh38.':scenario}</p></section></div>`;
  }else inside=`<div class="context">${esc(r.note)}</div>`;
  $('detail').innerHTML='<section class="panel">'+head+inside+'</section>'+cards+evidence(r);
  $('backSite').onclick=()=>move(-1);$('nextSite').onclick=()=>move(1);
  all('.explain').forEach(b=>b.onclick=()=>showTab('methods'));
}


function showTab(p){
  tab=p;
  for(const b of all('nav button')){
    const active=b.dataset.page===p;
    $(b.dataset.page).hidden=!active;b.classList.toggle('current',active);b.setAttribute('aria-pressed',String(active));
  }
  $('heading').textContent={screen:results?.mode==='fasta'?'Splice site survey':'Splice junctions',summary:'Run summary',methods:'Methods and validation'}[p];
  $('warning').hidden=p!=='screen'||!$('warning').textContent;
  window.scrollTo(0,0);
}
function summary(){
  const d=results.diag,r=results.rows,vcf=results.mode==='vcf',t=count(r,'status'),w=Object.entries(d.warnings),l=Object.entries(d.counts);
  const metrics=[['Input records',num(d.records)],...(vcf?[['ALT alleles considered',num(d.alleles)],['Excluded by filters or GT',num(d.filtered)],['Unsupported records or alleles',num(d.skipped)]]:[['Partial motif windows',num(d.partial)]]),['Outside local coverage',num(d.outside)],['Junction and imported rows',num(r.length)],['Locally scored rows',num(r.filter(x=>x.delta!=null).length)],['Genes represented',num(new Set(r.map(x=>x.gene)).size)]];
  if(results.rna)metrics.push(['STAR rows',num(d.junctions)],['Matched junctions',num(d.matched)]);
  $('summary').innerHTML=`<h2>Input and coverage</h2><p>${vcf?`Variants were screened independently. ${results.pass?'Only PASS and unfiltered records were eligible.':'All FILTER values were eligible.'} ${results.sample?'The selected GT sample number was '+results.sample+'.':'All ALT alleles were considered, regardless of genotype.'}`:'Each FASTA record was compared with annotated motifs on the forward genomic interval.'} One input may overlap multiple sites. Outside coverage means no local result, and cannot exclude a splicing effect.</p>
  ${w.length?'<h3>Checks to review</h3>'+table(['Warning','Count'],w):''}
  <div class="methodgrid"><div>${table(['Measure','Count'],metrics)}</div><div>${table(['Result','Rows'],Object.entries(t))}</div></div>
  ${l.length?'<h3>Excluded or out-of-range inputs</h3>'+table(['Reason','Count'],l)+`<p>JSON includes the first ${num(results.log.length)} input line or record references.</p>`:''}
  <h2>Data handling</h2><p>The app runs locally in your browser. No file is uploaded. Exports can contain sensitive variants, genomic intervals and RNA counts. Store them securely. Only open external database links if you wish to share the public record identifier with that site.</p>
  <button id="reset" class="outline">Clear results and restore ClinVar example</button>`;
  $('reset').onclick=()=>demo('vcf');
  const issues=(t['REF mismatch']||0)+d.skipped+d.partial+d.outside+d.filtered+w.length;
  $('warning').innerHTML=issues?`${t['REF mismatch']?num(t['REF mismatch'])+' REF mismatches. ':''}${d.outside?num(d.outside)+' outside local coverage. ':''}Review the input checks. <button id="review">Run summary</button>`:'';
  if(issues)$('review').onclick=()=>showTab('summary');
}
function validateBox(){
  const {all_matched_motifs:a,noncore_only:b,audit:v}=examples.validation;
  $('assay').innerHTML=`<p>We compared loss of motif strength (−Δ bits) with the published MFASS <code>strong_lof</code> reporter label in <a href="https://pubmed.ncbi.nlm.nih.gov/30503770/" target="_blank" rel="noopener noreferrer">Chong et al.</a> ${num(a.n)} of ${num(v.published_labeled)} labeled variants matched an internal MANE exon and its full motif. This covers ${(100*a.n/v.published_labeled).toFixed(1)}% of that assay. The score was evaluated only on that subset.</p>
    ${table(['Matched subset','Variants','Assay positive','AUROC (95% CI)','Average precision'],[a,b].map((v,i)=>[i?'Outside the two-base core':'All scored motifs',num(v.n),num(v.positive),v.auroc.toFixed(3)+' ('+v.auroc_95ci.map(n=>n.toFixed(3)).join('–')+')',v.average_precision.toFixed(3)]))}
    <p>At the review rule of any core change or a loss of at least 2 bits, ${a.true_positive} of ${a.positive} assay positives were flagged and ${a.false_positive} assay negatives were also flagged. ${a.false_negative} assay positives within coverage were missed. Confidence intervals use 1,000 resamples by exon. This reporter assay cannot establish clinical accuracy or tissue-specific effects.</p>`;
}
function move(step){
  const i=visible.indexOf(selected)+step;
  if(!visible[i])return;
  selected=visible[i];page=Math.floor(i/pageSize);renderList();renderDetail();
  $('list').querySelector('.selected')?.scrollIntoView({block:'nearest'});
}
function renderList(){
  const start=page*pageSize,subset=visible.slice(start,start+pageSize),last=start+subset.length;
  $('list').innerHTML=subset.map((r,i)=>`<button class="record ${classes[r.status]} ${r===selected?'selected':''}" aria-pressed="${r===selected}" title="${esc(r.status+' · '+shortLocus(r))}" data-i="${start+i}">
    <span><b><i class="flag"></i>${esc(r.gene)}</b><small>${esc(shortLocus(r))}</small></span>
    <span>${r.site||'Imported'}<small>${r.exon?'E'+r.exon+' · '+(offsetText(r)||'site'):'SpliceAI'}</small></span>
    <em>${deltaLabel(r.delta).replace('-','−')}</em></button>`).join('')||'<div class="empty">No results to display</div>';
  $('paging').textContent=(visible.length?(start+1)+'–'+last:'0')+' of '+num(visible.length);
  $('prevList').disabled=page===0;$('nextList').disabled=last>=visible.length;
  $('total').textContent=num(visible.length);
}
function filter(keep=false){
  if(!results)return;
  const q=$('search').value.trim().toLowerCase().replaceAll(',',''),s=$('filter').value,k=$('side').value;
  const priority={'REF mismatch':0,'Core change':1,Weaker:2,Stronger:3,Imported:4,Review:5,'Small shift':6,Reference:7,Unscored:8};
  visible=results.rows.filter(r=>(s==='all'||s===r.status||(s==='hasAI'&&r.spliceAI?.length))&&(k==='all'||r.site===k)&&(!q||[r.gene,r.tx,r.id,'chr'+r.ch+':'+r.pos,r.status,r.site].join(' ').toLowerCase().includes(q)));
  const guided=r=>results.example&&r.id==='15970'?-1:priority[r.status];
  if(order===0)visible.sort((a,b)=>guided(a)-guided(b)||(a.delta??0)-(b.delta??0));
  if(order===1)visible.sort((a,b)=>(a.delta??Infinity)-(b.delta??Infinity));
  if(order===4)visible.sort((a,b)=>Math.max(-1,...(b.spliceAI||[]).map(x=>x.max))-Math.max(-1,...(a.spliceAI||[]).map(x=>x.max)));
  if(order===2)visible.sort((a,b)=>a.gene.localeCompare(b.gene)||(a.exon??0)-(b.exon??0)||b.side-a.side);
  $('sortLabel').textContent=['Priority','Δ bits ↑','Gene A–Z','Input order','SpliceAI ↓'][order];
  if(!keep||!visible.includes(selected))selected=visible[0];
  page=Math.max(0,Math.floor(visible.indexOf(selected)/pageSize));renderList();renderDetail();
  $('list').scrollTop=0;
  if(keep)$('list').querySelector('.selected')?.scrollIntoView({block:'nearest'});
}
function complete(data,example){
  $('open').onclick=openClean;
  results={...data,example,app:'SpliceStudio 1.0.0'};
  const vcf=results.mode==='vcf',n=results.diag.records;
  $('sourceMeta').innerHTML=`<strong>${example?(vcf?'NCBI ClinVar example':'NCBI RefSeq example'):'Local '+(vcf?'VCF':'FASTA')}</strong><i class="dot"></i>${num(n)} ${vcf?'records':'intervals'}<i class="dot"></i>GRCh38<i class="dot"></i>MANE Select 1.4`;
  $('vcfdemo').classList.toggle('active',example&&vcf);$('fademo').classList.toggle('active',example&&!vcf);
  $('filter').innerHTML='<option value="all">All results</option>'+Object.entries(count(results.rows,'status')).map(([s,n])=>`<option value="${s}">${s} (${num(n)})</option>`).join('');
  const annotated=results.rows.filter(x=>x.spliceAI?.length).length;
  if(annotated)$('filter').insertAdjacentHTML('beforeend','<option value="hasAI">SpliceAI supplied ('+annotated+')</option>');
  $('side').value='all';$('search').value='';order=vcf?0:3;
  $('original').hidden=!example;$('download').disabled=false;
  summary();filter();showTab('screen');
  $('file').value='';$('text').value='';$('rna').value='';
}
function cancel(){
  if(worker)worker.terminate();worker=null;$('busy').close();
}
function run(file,settings,example=false){
  if(worker)cancel();
  $('toast').hidden=true;$('progress').textContent='Reading the local GRCh38 reference…';
  $('busy').showModal();
  function failure(message){
    cancel();toast(message);
    if(results){$('open').onclick=()=>{$('newDialog').showModal()}}
    if(!results)$('detail').innerHTML='<section class="panel empty">'+esc(message)+'</section>';
  }
  const script=$('worker').textContent+'\nconst engine=createEngine('+$('db').textContent+`);\n
    self.onmessage=async({data})=>{
      try{
        const output=await engine.screen(data.file,data.settings,n=>self.postMessage({progress:n}));
        self.postMessage({output});
      }catch(e){self.postMessage({error:e.message||'Input error'})}
    };`;
  const url=URL.createObjectURL(new Blob([script],{type:'text/javascript'}));
  try{
    worker=new Worker(url);
    worker.onerror=e=>failure(e.message||'Cannot start analysis. Open the local HTML in a current browser.');
    worker.onmessage=({data})=>{
      if(data.progress){$('progress').textContent=num(data.progress)+' records processed';return}
      if(data.error){failure(data.error);return}
      cancel();complete(data.output,example);
    };
    worker.postMessage({file,settings});
  }catch(e){failure(e.message)}
  finally{URL.revokeObjectURL(url)}
}
function demo(m){run(examples[m],{mode:m},true)}
function configure(m,clear=true){
  mode=m;
  if(clear){$('file').value='';$('text').value='';$('paste').open=false;preview=false}
  const v=m==='vcf';
  $('fileText').textContent='Drop a file or choose one';
  $('acceptText').textContent=v?'VCF · VCF.GZ · BGZF':'FASTA · FA · FASTA.GZ';
  $('usevcf').classList.toggle('active',v);$('usefa').classList.toggle('active',!v);
  $('format').textContent=v?'Include the #CHROM header. Use GRCh38 chromosome names or versioned RefSeq accessions.':'Use a header such as >NC_000017.11:63917101-63918900 and forward genomic DNA. Up to 10 Mb per interval. No gaps or transcript FASTA.';
  $('vcfOpts').hidden=!v;$('text').placeholder=v?'Paste tab-delimited VCF including its header':'Paste one or more genomic FASTA records';
}
function save(name,blob){
  const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=name;
  document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),30000);
}
function menu(on){$('exports').hidden=!on;$('download').setAttribute('aria-expanded',String(on))}
function openClean(){configure(results?.mode||'vcf');$('sample').value=0;$('pass').checked=true;$('rna').value='';$('newDialog').showModal()}
$('open').onclick=openClean;
$('close').onclick=()=>$('newDialog').close();
$('cancel').onclick=cancel;$('busy').oncancel=e=>{e.preventDefault();cancel()};
$('vcfdemo').onclick=()=>demo('vcf');$('fademo').onclick=()=>demo('fasta');
$('usevcf').onclick=()=>configure('vcf');$('usefa').onclick=()=>configure('fasta');
$('file').onchange=()=>{const f=$('file').files[0];if(!f)return;$('text').value='';$('paste').open=false;preview=false;$('fileText').textContent='File selected · '+num(f.size)+' bytes'};
$('fill').onclick=()=>{$('text').value=examples[mode];$('paste').open=true;$('file').value='';$('fileText').textContent='NCBI example selected';preview=true};
$('text').oninput=()=>{preview=false;$('file').value='';$('fileText').textContent=$('text').value.trim()?'Pasted input selected':'Drop a file or choose one'};
$('submit').onclick=()=>{
  const file=$('file').files[0]||$('text').value.trim(),rna=$('rna').files[0],sample=mode==='vcf'?Number($('sample').value):0;
  if(!file){$('fileText').textContent='Choose a file, paste text or use an example';return}
  if(!Number.isSafeInteger(sample)||sample<0){$('sample').focus();return}
  $('newDialog').close();run(file,{mode,pass:$('pass').checked,rna,sample},preview&&!rna);
};
$('search').oninput=()=>filter();$('filter').onchange=()=>filter();$('side').onchange=()=>filter();
$('sort').onclick=()=>{order=(order+1)%(results?.rows.some(r=>r.spliceAI?.length)?5:4);filter()};
$('list').onclick=e=>{
  const b=e.target.closest('button');if(!b)return;
  selected=visible[+b.dataset.i];renderList();renderDetail();
  if(window.innerWidth<761)$('detail').scrollIntoView({block:'start'});
};
for(const [id,step] of [['prevList',-1],['nextList',1]])$(id).onclick=()=>{page+=step;selected=visible[page*pageSize];renderList();renderDetail();$('list').scrollTop=0};
all('nav button').forEach(b=>b.onclick=()=>showTab(b.dataset.page));
$('download').disabled=true;$('download').onclick=()=>menu($('exports').hidden);
document.addEventListener('click',e=>{if(!e.target.closest('#download'))menu(false)});
document.addEventListener('keydown',e=>{if(e.key==='Escape')menu(false)});
$('ppt').onclick=()=>save('SpliceStudio_'+selected.gene+'_exon'+selected.exon+'_'+selected.site+'.pptx',makeSlide(selected,pptBlank));
$('tsv').onclick=()=>save('SpliceStudio_'+results.mode+'.tsv',new Blob([asTsv(results)],{type:'text/tab-separated-values'}));
$('json').onclick=()=>save('SpliceStudio_run.json',new Blob([JSON.stringify(results)],{type:'application/json'}));
$('original').onclick=()=>save(results.mode==='vcf'?'ClinVar.vcf':'RefSeq.fa',new Blob([examples[results.mode]],{type:'text/plain'}));
all('.sources a').forEach(a=>{a.target='_blank';a.rel='noopener noreferrer'});
window.matchMedia('(max-width:599px)').addEventListener('change',()=>{if(selected)renderDetail()});
validateBox();demo('vcf');

