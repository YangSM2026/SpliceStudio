/* SpliceStudio human GRCh38 screen. Coordinates are one-based inclusive except cut. */
function createEngine(ref){
  'use strict';
  const R=ref.r, cache=new Map();
  function demand(x,msg){if(!x)throw Error(msg)}
  const bases={A:'T',C:'G',G:'C',T:'A',N:'N'};
  const rc=s=>[...s].reverse().map(b=>bases[b]||'N').join('');
  function chromosome(name) {
    const n=String(name).trim().toUpperCase().replace(/^CHR/,'');
    if(Object.hasOwn(ref.accessions,n))return ref.accessions[n];
    if(/^NC_0000(?:0[1-9]|1\d|2[0-4])\.\d+$/.test(n))throw Error('Incompatible RefSeq accession '+n+'. Use the GRCh38 chromosome version.');
    return Object.hasOwn(ref.size,n)?n:null;
  }
  function buildCheck(line) {
    demand(!/GRCh(?:3[0-7]|39)|\bhg(?:1[6789]|3[67])\b|\bb37\b|CHM13|\bhs1\b|GCF_000001405\.(?:1[0-9]|2[0-5])\b/i.test(line),'The input declares a different genome build. Use GRCh38 coordinates. No liftover is performed.');
  }
  // Stream both ordinary gzip and concatenated BGZF members without loading an entire VCF.
  async function* bytes(file) {
    const head=new Uint8Array(await file.slice(0,18).arrayBuffer());
    if(head[0]!==31||head[1]!==139){yield* file.stream();return}
    demand(typeof DecompressionStream!=='undefined','This browser needs uncompressed files. Unzip the input first.');
    if(head[12]===66&&head[13]===67&&(head[3]&4)){
      let offset=0;
      while(offset<file.size){
        const part=new Uint8Array(await file.slice(offset,offset+4*1024*1024).arrayBuffer());
        let j=0;
        while(j+18<=part.length){
          demand(part[j+12]===66&&part[j+13]===67,'Invalid BGZF block. Decompress the file first.');
          const n=1+part[j+16]+256*part[j+17];
          demand(n>=26 && offset+j+n<=file.size,'Truncated BGZF data.');
          if(j+n>part.length)break;
          const chunk=new Blob([part.subarray(j,j+n)]);
          yield* chunk.stream().pipeThrough(new DecompressionStream('gzip'));
          j+=n;
        }
        demand(j>0,'Unreadable BGZF block.');
        offset+=j;
      }
    }else yield* file.stream().pipeThrough(new DecompressionStream('gzip'));
  }
  async function* lines(file) {
    if(typeof file==='string'){
      for(const s of file.split(/\r?\n/))yield s;
      return;
    }
    const decoder=new TextDecoder('utf-8',{fatal:true});let tail='';
    for await(const chunk of bytes(file)){
      const a=(tail+decoder.decode(chunk,{stream:true})).split('\n');
      tail=a.pop();
      for(const s of a)yield s.endsWith('\r')?s.slice(0,-1):s;
      demand(tail.length<64000000,'A single line exceeds 64 MB. Use wrapped FASTA or a smaller VCF.');
    }
    tail+=decoder.decode();if(tail)yield tail;
  }

  // A cut is the number of genomic bases before a boundary in forward orientation.
  const cuts=(ex,i,plus)=>plus?[ex[i][1],ex[i+1][0]-1]:[ex[i][0]-1,ex[i+1][1]];
  async function index(ch){
    if(cache.has(ch))return cache.get(ch);
    demand(typeof DecompressionStream!=='undefined','Use a current Chrome, Firefox, Edge or Safari browser to open the compressed reference.');
    const bytes=Uint8Array.from(atob(ref.shards[ch]),c=>c.charCodeAt(0));
    const genes=await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).json();
    const out=[];
    for(const gene of genes){
      const [,tx,s,ex,all]=gene;
      for(let i=0;i<ex.length-1;i++){
        const pair=cuts(ex,i,s==='+');
        for(let side=0;side<2;side++){
          const cut=pair[side],k=(i*2+side)*2*R;
          out.push({gene,cut,i,side,w:all.slice(k,k+2*R)});
        }
      }
    }
    out.sort((a,b)=>a.cut-b.cut);
    if(cache.size>=3)cache.delete(cache.keys().next().value);
    cache.set(ch,out);
    return out;
  }
  function* near(idx,lo,hi){
    let l=0,r=idx.length;
    while(l<r){const m=(l+r)>>1;if(idx[m].cut+R<lo)l=m+1;else r=m}
    for(let j=l;j<idx.length&&idx[j].cut-R+1<=hi;j++)yield idx[j];
  }
  const offset=x=>x<0?x:x+1;
  function site(ch,h){
    const {gene:[gene,tx,strand,ex],cut,i,side,w}=h;
    const plus=strand==='+', pre=side?20:3, post=side?3:6;
    const exon=i+side, seq=w.slice(R-pre,R+post);
    const core=side?pre-2:pre;
    const lo=cut-(plus?pre:post)+1,hi=cut+(plus?post:pre);
    const refCore=seq.slice(core,core+2);
    const cds=ex[exon][2],len=ex[exon][1]-ex[exon][0]+1;
    const internal=exon>0&&exon<ex.length-1;
    const frame=internal&&cds===len&&ex.slice(0,exon).some(x=>x[2])&&ex.slice(exon+1).some(x=>x[2])?
      (cds%3?'Frame shift':'In frame'):null;
    const span=([a,b])=>[Math.min(a,b)+1,Math.max(a,b)];
    const intron=span(cuts(ex,i,plus));
    const bypass=internal?span([cuts(ex,exon-1,plus)[0],cuts(ex,exon,plus)[1]]):null;
    return {ch,gene,tx,strand,cut,side,site:side?'Acceptor':'Donor',exon:exon+1,exons:ex.length,lo,hi,pre,core,seq,refCore,len,cds,frame,internal,intron,bypass};
  }
  function score(r,alt){
    const weights=ref.pwm[r.ch][r.side].weights;
    const bits=s=>[...s].reduce((t,b,i)=>t+weights[i][b],0);
    if(!/^[ACGT]+$/.test(r.seq+alt))return {...r,status:'Unscored',note:'Ambiguous reference or query base in motif'};
    const refBits=bits(r.seq), altBits=bits(alt),delta=altBits-refBits;
    const altCore=alt.slice(r.core,r.core+2), coreChanged=altCore!==r.refCore;
    return {...r,altSeq:alt,altCore,coreChanged,refBits,altBits,delta,
      status:coreChanged?'Core change':delta<=-2?'Weaker':delta>=2?'Stronger':r.seq===alt?'Reference':'Small shift'};
  }
  function readSA(info,alt,warn) {
    const field=info.match(/(?:^|;)SpliceAI=([^;]+)/i);
    if(!field)return [];
    const out=[];
    for(const part of field[1].split(',')){
      const a=part.split('|');
      if(a[0].toUpperCase()!==alt)continue;
      if(a.length!==10||!a[1]||a[1]==='.'||!a.slice(2,6).every(x=>/^(?:\d+(?:\.\d*)?|\.\d+)$/.test(x)&&Number(x)<=1)||
         !a.slice(6,10).every(x=>/^-?\d+$/.test(x)&&Number.isSafeInteger(Number(x)))){warn('Incomplete SpliceAI fields ignored');continue}
      const ds=a.slice(2,6).map(Number),dp=a.slice(6,10).map(Number),max=Math.max(...ds),k=ds.indexOf(max);
      out.push({gene:a[1],ds,dp,max,event:['Acceptor gain','Acceptor loss','Donor gain','Donor loss'][k],distance:dp[k]});
    }
    return out;
  }
  async function attachRNA(file,rows,diag){
    const keys=new Map();
    for(const r of rows)for(const f of ['intron','bypass'])if(r[f]){
      const k=[r.ch,...r[f],r.strand==='+'?1:2].join(':');
      if(!keys.has(k))keys.set(k,[]);
      keys.get(k).push([r,f==='intron'?'reads':'skipReads']);
    }
    const seen=new Set();
    for await(const l of lines(file)){
      if(!l.trim()||l.startsWith('#'))continue;
      const a=l.trim().split(/\s+/);
      demand(a.length===9&&a.slice(1).every(v=>/^\d+$/.test(v))&&Number(a[2])>=Number(a[1])&&/^[012]$/.test(a[3]),'Expected a STAR SJ.out.tab file with nine columns.');
      diag.junctions++;
      const ch=chromosome(a[0]);
      if(!ch||a[3]==='0')continue;
      const k=[ch,...a.slice(1,4)].join(':');
      if(!keys.has(k))continue;
      demand(!seen.has(k),'Duplicate STAR junction in the matching rows. Provide one sample at a time.');
      seen.add(k);diag.matched++;
      for(const [r,field] of keys.get(k))r[field]=Number(a[6]);
    }
    demand(diag.junctions,'The STAR file has no junctions.');
  }
  async function screen(file,options={},progress=()=>{}){
    const opt={mode:'vcf',pass:true,sample:0,rna:null,...options};
    const rows=[],log=[],diag={records:0,alleles:0,filtered:0,outside:0,skipped:0,partial:0,junctions:0,matched:0,counts:{},warnings:{}};
    const warn=(k)=>diag.warnings[k]=(diag.warnings[k]||0)+1;
    function audit(where,reason){
      diag.counts[reason]=(diag.counts[reason]||0)+1;
      if(log.length<1000)log.push({where,reason});
    }
    function add(r){
      demand(rows.length<75000,'More than 75,000 junction rows. Split the input by chromosome or region and rerun.');
      rows.push(r);
    }
    let line=0;
    if(opt.mode==='vcf'){
      let header=false,assembly=false,hasGT=false,idx,lastCh,clinvar=false;
      for await(const l of lines(file)){
        line++;if(!l.trim())continue;
        if(l[0]==='#'){
          if(/^##(?:reference|assembly|contig)=/i.test(l)){
            buildCheck(l);if(/GRCh38|hg38|b38\b/i.test(l))assembly=true;
            const m=l.match(/^##contig=<ID=([^,>]+).*?length=(\d+)/i);
            if(m){const c=chromosome(m[1]);if(c)demand(ref.size[c]===Number(m[2]),'Chromosome length conflicts with GRCh38 for '+c+'.')}
          }
          if(/^##source=ClinVar\s*$/i.test(l))clinvar=true;
          if(l.startsWith('#CHROM')){
            const a=l.split('\t');
            demand(a.slice(0,8).join(' ')==='#CHROM POS ID REF ALT QUAL FILTER INFO','Expected a tab-delimited VCF column header.');
            demand(opt.sample===0||a.length>=9+opt.sample,'There is no such sample column in the VCF.');
            header=true;hasGT=a.length>9;
          }
          continue;
        }
        demand(header,'Missing #CHROM header. Use a tab-delimited VCF with at least eight columns.');
        const a=l.split('\t',Math.max(8,9+opt.sample));
        demand(a.length>=8&&/^[1-9]\d*$/.test(a[1])&&Number.isSafeInteger(+a[1]),'Invalid VCF row at line '+line+'.');
        diag.records++;
        if(diag.records%5000===0)progress(diag.records);
        const ch=chromosome(a[0]),pos=Number(a[1]),refA=a[3].toUpperCase(),where='Line '+line;
        if(opt.pass&&!['PASS','.'].includes(a[6])){diag.filtered++;audit(where,'Excluded by FILTER');continue}
        if(!ch||pos+refA.length-1>ref.size[ch]){diag.skipped++;audit(where,'Unsupported contig or coordinate');continue}
        const alts=a[4].toUpperCase().split(',');
        let called=null;
        if(opt.sample){
          const j=a[8]?.split(':').indexOf('GT');
          const gt=j>=0?a[8+opt.sample]?.split(':')[j]:null;
          demand(gt&&/^(?:\.|\d+)(?:[|/](?:\.|\d+))*$/.test(gt),'Missing or invalid GT field at line '+line+'.');
          called=new Set(gt.split(/[|/]/).filter(x=>x!=='.').map(Number));
          demand([...called].every(i=>i<=alts.length),'Invalid GT allele index at line '+line+'.');
        }
        if(lastCh!==ch){idx=await index(ch);lastCh=ch}
        for(let i=0;i<alts.length;i++){
          if(called&&!called.has(i+1)){diag.filtered++;audit(where,'ALT absent or missing in selected GT');continue}
          const alt=alts[i];
          diag.alleles++;
          if(!/^[ACGT]+$/.test(refA)||!/^[ACGT]+$/.test(alt)||refA===alt||Math.max(refA.length,alt.length)>1000){
            diag.skipped++;audit(where,'Symbolic, nonvariant, ambiguous or oversized allele');continue
          }
          const q={ch,pos,ref:refA,alt,line,filter:a[6],id:clinvar&&/^\d+$/.test(a[2])?a[2]:null};
          const sa=readSA(a[7],alt,warn);
          let hit=false,bad=false;
          for(const h of near(idx,pos,pos+refA.length-1)){
            const r={...site(ch,h),...q};
            hit=true;
            const plus=r.strand==='+',rel=plus?pos-r.cut-1:r.cut-pos;
            const j=pos-r.cut+R-1;
            const genomic=plus?h.w:rc(h.w);
            if(j<0||j+refA.length>genomic.length){
              r.spliceAI=sa.filter(x=>x.gene===r.gene);
              add({...r,status:'Unscored',note:'REF extends beyond the 50-base context'});continue
            }
            if(genomic.slice(j,j+refA.length)!==refA){
              bad=true;add({...r,status:'REF mismatch',note:'VCF REF differs from GRCh38. Check the build and strand.'});continue
            }
            r.verified=true;
            r.spliceAI=sa.filter(x=>x.gene===r.gene);
            if(refA.length!==1||alt.length!==1){add({...r,status:'Review',note:'Indel or multibase allele. Review transcript alignment manually.'});continue}
            r.offset=offset(rel);
            if(pos<r.lo||pos>r.hi){add({...r,status:'Unscored',note:'Within 25 bases of this junction, outside the scoring window'});continue}
            const n=r.pre+rel;
            add(score(r,r.seq.slice(0,n)+(plus?alt:rc(alt))+r.seq.slice(n+1)));
          }
          if(!hit){
            diag.outside++;audit(where+' · ALT '+(i+1),'Outside indexed junctions');
          }
          if(!bad)for(const item of sa){
            if(hit&&[...near(idx,pos,pos+refA.length-1)].some(h=>h.gene[0]===item.gene))continue;
            add({...q,gene:item.gene,status:'Imported',spliceAI:[item],note:'Imported SpliceAI record only. No matched local site for this gene. REF unverified.'});
          }
        }
      }
      if(!assembly)warn('No explicit GRCh38 build found. GRCh38 assumed.');
      if(hasGT&&!opt.sample)warn('All ALT alleles included regardless of genotype.');
    }else if(opt.mode==='fasta'){
      let current=null,dna=[];
      async function emit(){
        if(!current)return;
        const {ch,start,end,num}=current;
        const s=dna.join('').toUpperCase().replace(/[^ACGT]/g,'N');
        demand(s.length===end-start+1,'FASTA record '+num+' has '+s.length+' bases, but coordinates span '+(end-start+1)+'. Supply forward, ungapped genomic DNA.');
        const idx=await index(ch);
        let hit=0;
        // Compare both orientations at annotated bases when a reversed interval is plausible.
        let checked=0, discordant=0, reverseMatched=0, reverseCompared=0;
        for(const h of near(idx,start,end)){
          const low=h.cut-R+1,genomic=h.gene[2]==='+'?h.w:rc(h.w);
          for(let pos=Math.max(start,low);pos<=Math.min(h.cut+R,end);pos++){
            const b=genomic[pos-low];
            if(!bases[b]||b==='N')continue;
            if(s[pos-start]!=='N'){checked++;discordant+=Number(s[pos-start]!==b)}
            if(s[end-pos]!=='N'){reverseCompared++;reverseMatched+=Number(bases[s[end-pos]]===b)}
          }
        }
        if(checked>=20&&discordant>checked*.25){
          demand(!(reverseCompared>=20&&reverseMatched/reverseCompared>.94),'FASTA record '+num+' appears reverse complemented. Use forward genomic DNA.');
          warn('Low sequence agreement in a FASTA interval. Verify coordinates and assembly before interpreting scores.');
        }
        for(const h of near(idx,start,end)){
          const r=site(ch,h);
          if(end<r.lo||start>r.hi)continue;
          hit++;
          r.line=num;r.pos=r.lo;r.sourceStart=start;r.sourceEnd=end;
          if(start>r.lo||end<r.hi){diag.partial++;add({...r,status:'Unscored',note:'FASTA covers only part of this motif'});continue}
          const f=s.slice(r.lo-start,r.hi-start+1),a=r.strand==='+'?f:rc(f);
          if(a.includes('N')){add({...r,status:'Unscored',note:'Ambiguous FASTA base in this motif'});continue}
          const diffs=[...a].map((b,j)=>b!==r.seq[j]?j:-1).filter(j=>j>=0);
          r.changes=diffs.length;
          r.offsets=diffs.map(j=>offset(j-r.pre));
          const genomeSeq=r.strand==='+'?r.seq:rc(r.seq);
          r.ref=genomeSeq;r.alt=f;
          if(diffs.length===1){
            r.offset=r.offsets[0];const j=r.strand==='+'?diffs[0]:a.length-1-diffs[0];
            r.pos=r.lo+j;r.ref=genomeSeq[j];r.alt=f[j];
          }
          add(score(r,a));
        }
        if(!hit){diag.outside++;audit('Record '+num,'No annotated motif overlaps this interval')}
        progress(num);
      }
      for await(const l of lines(file)){
        line++;if(!l.trim())continue;
        if(l.startsWith('>')){
          await emit();dna=[];diag.records++;
          buildCheck(l);
          const m=l.match(/^>([^:\s]+):([\d,]+)-([\d,]+)(?:\s|$)/);
          demand(m,'FASTA needs a forward genomic range such as >NC_000017.11:63917101-63918900. Transcript sequences and unplaced reads cannot be aligned here.');
          const ch=chromosome(m[1]),start=Number(m[2].replaceAll(',','')),end=Number(m[3].replaceAll(',',''));
          demand(ch&&start>0&&end>=start&&end<=ref.size[ch]&&end-start<10000000,'Use a valid GRCh38 range on chr1–22, X or Y of at most 10 Mb per record.');
          current={ch,start,end,num:diag.records,n:0};continue;
        }
        const s=l.replace(/\s/g,'');
        demand(current&&/^[ACGTRYSWKMBDHVN]+$/i.test(s),'Expected ungapped DNA below a FASTA range header at line '+line+'.');
        current.n+=s.length;demand(current.n<=10000000,'Split FASTA records larger than 10 Mb.');
        dna.push(s);
      }
      await emit();
    }else throw Error('Choose VCF or FASTA.');
    demand(diag.records,'No data records were found.');
    if(opt.rna)await attachRNA(opt.rna,rows,diag);
    return {rows,diag,log,mode:opt.mode,rna:!!opt.rna,pass:opt.pass,sample:opt.sample,reference:ref.v};
  }
  return {screen,index,site};

}
if(typeof module!=="undefined")module.exports=createEngine;
