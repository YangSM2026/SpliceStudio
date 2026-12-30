
/** Integration screen using the NCBI archive, no sample or clinical metadata stored. */
'use strict';
const readline=require('node:readline'),fs=require('node:fs'),zlib=require('node:zlib'),assert=require('node:assert/strict');
const {createHash}=require('node:crypto');
const genes='MEN1|GH1|AIP|LDLR|HBB|GHR|BRCA1|CFTR|POU1F1|IGF1R|RET|CDKN1B|INS|GCK|HNF1A|HNF4A|CYP21A2|PROP1|FSHR|PHEX|TSHR|CASR';
const match=new RegExp('GENEINFO=('+genes+'):');
const app=require('../src/engine')(require('../data/grch38.json'));
async function main(){
  const vcf=process.argv[2]||'raw/clinvar.vcf.gz';
  const stream=fs.createReadStream(vcf),sha=createHash('sha256');
  stream.on('data',x=>sha.update(x));
  const subset=[];
  for await(const line of readline.createInterface({input:stream.pipe(zlib.createGunzip()),crlfDelay:Infinity})){
    if(line.startsWith('#')||match.test(line))subset.push(line);
  }
  const sha256=sha.digest('hex');
  const r=await app.screen(new Blob([subset.join('\n')]));
  const counts={};
  for(const e of r.rows)counts[e.status]=(counts[e.status]||0)+1;
  const data={sha256,genes:genes.split('|'),input:r.diag.records,outside:r.diag.outside,skipped:r.diag.skipped,rows:r.rows.length,
    scored:r.rows.filter(x=>x.delta!=null).length,verified:r.rows.filter(x=>x.verified).length,counts};
  console.log(JSON.stringify(data,null,2));
  if(sha256===require('../examples/sources.json').sources['clinvar.vcf.gz'].sha256){
    assert.equal(data.input,51268);assert.equal(data.rows,16465);assert.equal(data.scored,4778);assert(!counts['REF mismatch']);
  }else console.error('A different ClinVar snapshot was provided. Exact release assertions do not apply.');
}
main();

