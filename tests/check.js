
/* Run in the project root with Node >=22. Biological examples are the original NCBI records.
   Deliberately invalid records and metadata-only fixtures are for parser checks only. */
'use strict';
const fs=require('node:fs'),assert=require('node:assert/strict'),zlib=require('node:zlib');
const {createHash}=require('node:crypto');
const path=require('node:path');
const db=require('../data/grch38.json');
const eng=require('../src/engine')(db),{asTsv,makeSlide}=require('../src/export'),blank=require('../src/blank.json');
const vcf=fs.readFileSync('examples/ClinVar.vcf','utf8'),fa=fs.readFileSync('examples/RefSeq.fa','utf8');
const head=vcf.split('\n').filter(l=>l.startsWith('#')).join('\n')+'\n';
const gh=vcf.split('\n').find(l=>l.includes('\t15970\t'));
const fasta=s=>eng.screen(s,{mode:'fasta'});
const bgzf=s=>{
  const gz=zlib.gzipSync(s),h=Buffer.from(gz.subarray(0,10)),extra=Buffer.from([6,0,66,67,2,0,0,0]);
  h[3]|=4;extra.writeUInt16LE(gz.length+7,6);
  return Buffer.concat([h,extra,gz.subarray(10)]);
};
async function main(){
  const digest=createHash('sha256').update(fs.readFileSync('data/grch38.json')).digest('hex');
  assert.equal(digest,require('../data/manifest.json').index_sha256);
  const [v,f]=await Promise.all([eng.screen(vcf),fasta(fa)]);
  const byId=id=>v.rows.find(x=>x.id===String(id));
  assert.equal(v.rows.length,14);assert.equal(v.rows.filter(r=>r.delta!=null).length,12);
  assert.equal(v.rows.filter(r=>r.verified).length,14);
  const g=byId(15970),m=byId(428001),a=byId(3623910);
  assert.deepEqual([g.tx,g.strand,g.exon,g.offset,g.seq,g.altSeq,g.cds,g.frame],['NM_000515.5','-',3,1,'TCCGTGAGT','TCCATGAGT',120,'In frame']);
  assert.deepEqual(g.intron,[63917925,63918016]);
  assert.deepEqual(g.bypass,[63917925,63918345]);
  assert.deepEqual([a.tx,a.strand,a.exon,a.offset,a.refCore,a.altCore],['NM_003977.4','+',2,1,'GT','AT']);
  assert.deepEqual([m.tx,m.exon,m.offset,m.refCore,m.altCore,m.frame],['NM_001370259.2',3,-2,'AG','GG','Frame shift']);
  assert.equal(byId(2735661).status,'Weaker');assert.equal(byId(2770879).status,'Review');assert.equal(byId(324455).delta,undefined);
  assert.equal(f.diag.records,3);assert.equal(f.rows.length,36);
  assert(f.rows.every(x=>x.delta===0&&x.status==='Reference'));
  for(const r of v.rows)assert(f.rows.some(w=>w.tx===r.tx&&w.cut===r.cut&&w.seq===r.seq));
  console.log('PASS 14 real ClinVar records, 36 independent FASTA reference motifs, both strands, core and frame calculations');
  assert.deepEqual((await eng.screen(new Blob([zlib.gzipSync(vcf)]))).rows,v.rows);
  assert.deepEqual((await fasta(new Blob([zlib.gzipSync(fa)]))).rows,f.rows);
  assert.deepEqual((await eng.screen(new Blob([bgzf(vcf.slice(0,211)),bgzf(vcf.slice(211)),bgzf('')]))).rows,v.rows);
  await assert.rejects(eng.screen(new Blob([bgzf(vcf).subarray(0,-2)])),/Truncated/);
  const nc=gh.replace(/^17\t/,'NC_000017.11\t');
  assert.equal((await eng.screen(head+nc)).rows[0].delta,g.delta);
  await assert.rejects(eng.screen(head.replace('GRCh38','GRCh37')+gh),/different genome/);
  await assert.rejects(eng.screen(head+nc.replace('017.11','017.10')),/Incompatible/);
  await assert.rejects(eng.screen(gh),/header/);
  await assert.rejects(eng.screen(head+gh,{sample:1}),/no such sample/);
  const bad=await eng.screen(head+gh.replace('\tC\tT\t','\tT\tC\t'));
  assert.equal(bad.rows[0].status,'REF mismatch');assert.equal(bad.rows[0].delta,undefined);
  const filtered=await eng.screen(head+gh.replace('\t.\t.\t.','\t.\tLowQual\t.'));
  assert.equal(filtered.diag.filtered,1);
  const multi=vcf.split('\n').find(l=>l.includes('\t2735661\t')).replace('\tG\tC\t','\tG\tC,A\t').split('\t');
  multi[2]='.';assert.equal((await eng.screen(head+multi.join('\t'))).rows.length,2);
  const gt=head.trimEnd()+'\tFORMAT\tS1\n'+multi.join('\t')+'\tGT\t0|2';
  assert.equal((await eng.screen(gt,{sample:1})).rows[0].delta,byId(1035717).delta);
  assert.equal((await eng.screen(gt.replace('0|2','./.'),{sample:1})).rows.length,0);
  const ghseq=fa.split('>')[1].split('\n').slice(1).join(''),seq0=ghseq.slice(63918011-63917101,63918019-63917101+1);
  assert.equal((await fasta('>chr17:63918011-63918019\n'+seq0)).rows[0].seq,g.seq);
  assert.equal((await fasta('>chr17:63918011-63918018\n'+seq0.slice(0,-1))).rows[0].status,'Unscored');
  assert.equal((await fasta('>chr17:63918011-63918019\nN'+seq0.slice(1))).rows[0].status,'Unscored');
  await assert.rejects(fasta('>chr17:63918011-63918019\n'+seq0.slice(1)),/coordinates span/);
  await assert.rejects(fasta('>NM_000515.5\n'+ghseq),/forward genomic range/);
  await assert.rejects(fasta('>chr17:63917101-63918900\n'+[...ghseq].reverse().map(x=>({A:'T',T:'A',G:'C',C:'G'})[x]).join('')),/reverse complemented/);
  // Re-express one documented ClinVar allele in the NCBI motif to test format equivalence.
  const seq1=seq0.slice(0,5)+g.alt+seq0.slice(6);
  assert.equal((await fasta('>chr17:63918011-63918019\n'+seq1)).rows[0].delta,g.delta);
  const outside=await eng.screen(head+gh.replace('63918016','63917101'));
  assert.equal(outside.diag.outside,1);
  console.log('PASS gzip / BGZF, coordinates, accession version, REF rejection, allele selection, sample filtering, interval and orientation checks');
  // Zero placeholders test file structure only. These aren't public RNA or SpliceAI observations.
  const tag='SpliceAI=T|GH1|0|0|0|0|0|0|0|0';
  const star='17\t63917925\t63918016\t2\t2\t1\t0\t0\t0';
  const extra=await eng.screen(head+gh.slice(0,-1)+tag,{rna:star});
  assert.equal(extra.rows[0].spliceAI[0].max,0);assert.equal(extra.rows[0].reads,0);
  assert.equal(extra.rows[0].skipReads,undefined);assert.equal(extra.diag.matched,1);
  assert.equal((await eng.screen(head+gh,{rna:star.replace('\t2\t2','\t1\t2')})).diag.matched,0);
  assert.equal((await eng.screen(head+gh.slice(0,-1)+tag.replace('=T','=A'))).rows[0].spliceAI.length,0);
  assert.equal((await eng.screen(head+gh.slice(0,-1)+tag.slice(0,-2))).rows[0].spliceAI.length,0);
  await assert.rejects(eng.screen(head+gh,{rna:star+'\n'+star}),/Duplicate/);
  assert.equal(asTsv(v).trim().split('\n').length,15);
  console.log('PASS optional annotation and STAR parser checks, missing-count handling, TSV export');
  if(process.argv[2]){
    fs.mkdirSync(process.argv[2],{recursive:true});
    for(const r of [g,m,a,byId(2770879),f.rows[0]])fs.writeFileSync(path.join(process.argv[2],(r.id||'ref')+'.pptx'),Buffer.from(await makeSlide(r,blank).arrayBuffer()));
  }
  let introns=0,tx=0;
  for(const ch of Object.keys(db.shards)){
    const idx=await eng.index(ch);
    tx+=new Set(idx.map(h=>h.gene[1])).size;
    introns+=idx.length/2;
    for(const h of idx){
      const r=eng.site(ch,h);
      assert.equal(r.seq.length,r.side?23:9);
      assert.equal(r.seq.length,r.hi-r.lo+1);
      assert(r.intron[0]<=r.intron[1]&&r.hi<=db.size[ch]&&r.lo>0);
    }
  }
  assert.equal(introns,182989);assert.equal(tx,18186);
  console.log('PASS 24 chromosomes,',tx,'transcripts,',introns*2,'junction windows');
}
main();

