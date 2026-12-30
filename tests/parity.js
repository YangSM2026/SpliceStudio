
'use strict';
const assert=require('node:assert/strict'),fs=require('node:fs');
const eng=require('../src/engine.js')(require('../data/grch38.json'));
async function main(){
  const lines=fs.readFileSync(process.argv[2]||'raw/parity.tsv','utf8').trim().split('\n').map(s=>s.split('\t'));
  const vcf=['##reference=GRCh38','#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',...lines.map(([c,p,r,a])=>[c,p,'.',r,a,'.','PASS','.'].join('\t'))].join('\n');
  const out=await eng.screen(vcf);
  const lookup=new Map(out.rows.map(r=>[[r.line,r.side,r.cut].join(':'),r]));
  let diff=0;
  lines.forEach((a,i)=>{
    const r=lookup.get([i+3,a[8],a[9]].join(':'));
    assert(r?.delta!=null,'No scored match for '+(i+1));
    const d=Math.abs(r.delta+Number(a[6]));
    diff=Math.max(diff,d);
    assert(d<1e-8);
    assert.equal(r.coreChanged,a[7]==='True');
  });
  console.log('PASS',lines.length,'MFASS motif comparisons','maximum absolute difference',diff,'bits');
}
main();

