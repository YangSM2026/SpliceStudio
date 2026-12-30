
'use strict';
const fs=require('node:fs');
const app=require('../src/engine')(require('../data/grch38.json'));
const {asTsv,makeSlide}=require('../src/export');
async function main(){
  fs.mkdirSync('examples/exports',{recursive:true});
  for(const [mode,name] of [['vcf','ClinVar.vcf'],['fasta','RefSeq.fa']]){
    const result=await app.screen(fs.readFileSync('examples/'+name,'utf8'),{mode});
    fs.writeFileSync('examples/exports/'+name+'.tsv',asTsv(result));
    if(mode==='vcf')for(const id of ['15970','428001','3623910']){
      const r=result.rows.find(r=>r.id===id);
      const data=await makeSlide(r,require('../src/blank.json')).arrayBuffer();
      fs.writeFileSync('examples/exports/'+r.gene+'_'+id+'.pptx',Buffer.from(data));
    }
  }
}
main();

