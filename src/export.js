
// Store-only ZIP with UTF-8 names, using the same writer for TSV bundles and editable OOXML.
function packZip(files){
  const enc=new TextEncoder(),table=new Uint32Array(256);
  for(let i=0;i<256;i++){let c=i;for(let j=0;j<8;j++)c=c&1?0xedb88320^(c>>>1):c>>>1;table[i]=c}
  const chunks=[],central=[];let offset=0,dirSize=0;
  const u16=n=>[n&255,(n>>>8)&255],u32=n=>[...u16(n),...u16(n>>>16)];
  for(const [name,body] of Object.entries(files)){
    const key=enc.encode(name),bytes=typeof body==='string'?enc.encode(body):body;
    let crc=0xffffffff;
    for(const x of bytes)crc=table[(crc^x)&255]^(crc>>>8);
    crc=(crc^0xffffffff)>>>0;
    const common=[...u16(20),...u16(2048),...u16(0),...u16(0),...u16(33),...u32(crc),...u32(bytes.length),...u32(bytes.length),...u16(key.length),...u16(0)];
    const local=Uint8Array.from([80,75,3,4,...common,...key]);
    const record=Uint8Array.from([80,75,1,2,...u16(20),...common,...Array(10).fill(0),...u32(offset),...key]);
    chunks.push(local,bytes);central.push(record);dirSize+=record.length;offset+=local.length+bytes.length;
  }
  const tail=Uint8Array.from([80,75,5,6,0,0,0,0,...u16(central.length),...u16(central.length),...u32(dirSize),...u32(offset),0,0]);
  return new Blob([...chunks,...central,tail],{type:'application/zip'});
}
// Each label, junction and lollipop is an independent, editable PowerPoint object.
function makeSlide(r,pptBlank){
  const parts={...pptBlank},xml=[];
  const clean=v=>String(v??'').replace(/[\u0000-\u0008\u000B\u000C\u000E-\u001F]/g,'').replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
  const emu=v=>Math.round(v*914400),ink='192841',muted='536A80',teal='5352B7',rule='DBE4EB';
  function add(name,pr,text=''){
    const id=xml.length+2;
    xml.push(`<p:sp><p:nvSpPr><p:cNvPr id="${id}" name="${clean(name)} ${id}"/><p:cNvSpPr${text?' txBox="1"':''}/><p:nvPr/></p:nvSpPr><p:spPr>${pr}</p:spPr>${text}</p:sp>`);
  }
  const transform=(x,y,w,h)=>`<a:xfrm><a:off x="${emu(x)}" y="${emu(y)}"/><a:ext cx="${emu(w)}" cy="${emu(h)}"/></a:xfrm>`;
  const shape=k=>`<a:prstGeom prst="${k}"><a:avLst/></a:prstGeom>`;
  const fill=k=>`<a:solidFill><a:srgbClr val="${k.replace('#','')}"/></a:solidFill>`;
  function rect(x,y,w,h,col,label,oval=false){add(label,transform(x,y,w,h)+shape(oval?'ellipse':'rect')+fill(col)+'<a:ln><a:noFill/></a:ln>')}
  function label(t,x,y,w,height=0.36,pt=14,col=ink,bold=false,align='l',font='Arial'){
    add(String(t).slice(0,30),transform(x,y,w,height)+shape('rect')+'<a:noFill/><a:ln><a:noFill/></a:ln>',
      `<p:txBody><a:bodyPr wrap="none" anchor="ctr" lIns="0" rIns="0" tIns="0" bIns="0"><a:normAutofit/></a:bodyPr><a:lstStyle/><a:p><a:pPr algn="${align}"/><a:r><a:rPr lang="en-US" sz="${Math.round(pt*100)}" b="${bold?1:0}">${fill(col)}<a:latin typeface="${font}"/></a:rPr><a:t>${clean(t)}</a:t></a:r></a:p></p:txBody>`);
  }

  if(!r.seq)throw Error('Select a local splice site for the slide.');
  const orange='BE4419',blue='5245BD',pale='EBEAFA', neutral='EFF3F8';
  const title=`${r.gene}    ${r.site.toLowerCase()} at exon ${r.exon}`;
  label(title,.62,.32,9,.53,25,ink,true);
  label(r.status,9.62,.42,3,.4,16,blue,true,'r');
  label(`${r.tx}    ·    ${r.strand} strand    ·    ${shortLocus(r)}    ·    GRCh38`,.64,.97,12.0,.36,14,muted);
  rect(.62,1.48,12.04,.015,rule,'Rule');
  const [first,n]=visibleExons(r,9),span=10.66/n,bw=Math.min(span*.63,1.4);
  const mid=i=>1.32+span*(i+.5);
  rect(1.17,2.45,10.94,.024,'A7B2C6','Transcript axis');
  label(first>1?'…':'5′',.55,2.23,.58,.4,14,muted,false,'ctr');
  label(first+n<=r.exons?'…':'3′',12.15,2.23,.58,.4,14,muted,false,'ctr');
  for(let j=0;j<n;j++){
    const k=first+j,x=mid(j)-bw/2,on=k===r.exon;
    rect(x,2.18,bw,.55,on?blue:pale,`Exon ${k}`);
    label(String(k),x,2.25,bw,.36,14,on?'FFFFFF':ink,true,'ctr');
    if(on){
      const px=x+(r.side?0:bw);
      rect(px-.013,1.88,.026,.99,orange,'Selected junction');
      rect(px-.068,1.82,.136,.136,orange,'Site pin',true);
    }
  }
  label(`Exons ${first}–${first+n-1} of ${r.exons} in transcript order. Orange marks the selected boundary. Spacing is schematic.`,.65,2.98,12.04,.28,12,muted);
  const width=Math.min(10.45/r.seq.length,.73),x0=2.02;
  const mark=r.core;
  const axis=i=>x0+width*i+(i>=r.pre?.10:0);
  label('Offset',.65,3.48,1.3,.3,12,muted);
  label('REF',.65,3.88,1.3,.39,14,ink,true);
  label('Query',.65,4.45,1.3,.39,14,ink,true);
  for(let j=0;j<r.seq.length;j++){
    const x=axis(j),core=j===mark||j===mark+1;
    label(offsetLabel(j-r.pre),x,3.47,width-.035,.3,11,muted,false,'ctr');
    for(const [idx,s] of [r.seq,r.altSeq].entries()){
      const y=3.85+idx*.57,diff=idx&&s&&s[j]!==r.seq[j];
      rect(x,y,width-.035,.46,diff?'FCE4D6':core?pale:neutral,'Base background');
      label(s?s[j]:'–',x,y,width-.035,.46,15,diff?orange:core?blue:ink,true,'ctr','Courier New');
    }
  }
  rect(axis(r.pre)-.075,3.44,.017,1.5,blue,'Exon boundary');
  label('Motif comparison in transcript orientation. Purple marks the reference core. Orange marks a changed base.',.65,5.08,12.04,.34,12,muted);
  rect(.62,5.58,12.04,.014,rule,'Rule');
  label(r.delta==null?'No local score':`Local score     ${fmtBits(r.refBits)}  →  ${fmtBits(r.altBits)} bits       Δ ${deltaLabel(r.delta)} bits`,.64,5.8,8.9,.39,17,ink,true);
  label(r.altCore?`Core    ${r.refCore}  →  ${r.altCore}`:'',9.55,5.8,3.06,.39,17,blue,true,'r');
  label(r.note||'The score measures sequence similarity at this splice site. RNA evidence is needed to establish a splicing effect.',.65,6.34,12.1,.34,13,muted);
  label(`SpliceStudio 1.0.0    ·    NCBI MANE Select v1.4${r.id?'    ·    ClinVar '+r.id:''}    ·    Research use only`,.65,6.88,12.1,.31,11,muted);
  parts['ppt/slides/slide1.xml']=parts['ppt/slides/slide1.xml'].replace('</p:spTree>',xml.join('')+'</p:spTree>');
  return packZip(parts);

}

function shortLocus(r){
  const loc='chr'+r.ch+':'+Number(r.pos).toLocaleString('en-US');
  if(r.changes===0||r.changes>1||!r.ref)return loc+'–'+Number(r.hi).toLocaleString('en-US');
  const shrink=s=>s.length>7?s.length+' bp':s;
  return loc+' '+shrink(r.ref)+'›'+shrink(r.alt);
}
function visibleExons(r,limit=7){
  const n=Math.min(limit,r.exons),first=Math.max(1,Math.min(r.exons-n+1,r.exon-Math.floor(n/2)));
  return [first,n];
}
function offsetLabel(j){return j<0?String(j):'+'+(j+1)}
function fmtBits(x){return x==null?'—':Number(x).toFixed(2)}
function deltaLabel(x){return x==null?'—':(x>0?'+':'')+fmtBits(x)}
function asTsv(data){
  const names=['line','ch','pos','ref','alt','id','filter','gene','tx','strand','exon','exons','site','offset','offsets','lo','hi','seq','altSeq','refCore','altCore','refBits','altBits','delta','status','note','intron','reads','bypass','skipReads','len','cds','frame','spliceAI'];
  const header=['input_line_or_record','chrom','position_1based','genomic_ref','genomic_query','ClinVar_ID','VCF_FILTER','gene','MANE_Select','strand','exon','exon_count','site','offset','FASTA_offsets','window_start','window_end','ref_motif','query_motif','ref_core','query_core','ref_bits','query_bits','delta_bits','screen','note','intron_start_end','STAR_unique','bypass_start_end','STAR_bypass_unique','exon_bp','exon_cds_bp','frame_if_skipped','SpliceAI_JSON'];
  function cell(x){
    if(x==null)return '';
    if(typeof x==='number')return Number.isInteger(x)?String(x):x.toFixed(6);
    if(typeof x==='object')return JSON.stringify(x);
    const v=String(x).replace(/[\t\r\n]/g,' ');
    return /^[\s]*[+=@-]/.test(v)&&v!=='-'&&v!=='+'?"'"+v:v;
  }
  return header.join('\t')+'\n'+data.rows.map(r=>names.map(k=>cell(r[k])).join('\t')).join('\n')+'\n';
}
if(typeof module!=='undefined')module.exports={makeSlide,asTsv,visibleExons,shortLocus};

