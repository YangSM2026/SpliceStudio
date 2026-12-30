"""Score only fully matched assay exons. No assay data enter the reference weights."""
import sys, json, csv, gzip, base64, argparse
from pathlib import Path
from collections import Counter,defaultdict
from reference import fetch, sha, BASES, CHRS
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score

SOURCES={"mfass.tsv":"https://raw.githubusercontent.com/KosuriLab/MFASS/master/processed_data/snv/snv_data_clean.txt"}
rc=lambda s:s[::-1].translate(str.maketrans("ACGT","TGCA"))
def check(raw,boot=1000):
    fetch(raw,SOURCES)
    ref=json.load(open("data/grch38.json"))
    audit=Counter()
    bychr=defaultdict(list)
    records=[]
    with (raw/"mfass.tsv").open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            if r["category"]!="mutant" or r["strong_lof"] not in ("TRUE","FALSE"):continue
            audit["published_labeled"]+=1
            y=int(r["strong_lof"]=="TRUE")
            audit["published_positive"]+=y
            ch=r["chr"].removeprefix("chr")
            if ch not in CHRS or any(r[k] in ("NA","") for k in ("start_hg38_0based","end_hg38_0based","snp_position_hg38_1based")):
                audit["no_primary_mapping"]+=1
                continue
            bychr[ch].append((r,y))
    for ch,rows in bychr.items():
        genes=json.loads(gzip.decompress(base64.b64decode(ref["shards"][ch])))
        known={}
        for gene,tx,s,ex,seq in genes:
            for i,(lo,hi,_) in enumerate(ex[1:-1],1):
                known[(lo,hi,s)]=(seq[100*i-50:100*i],seq[100*i:100*i+50])
        for r,y in rows:
            p=int(r["snp_position_hg38_1based"])
            start,end=int(r["start_hg38_0based"]),int(r["end_hg38_0based"])
            a,b=int(r['intron1_len']),int(r['intron2_len'])
            lo,hi,s=start+a+1,end-b,r["strand"]
            windows=known.get((lo,hi,s))
            if not windows:
                audit["no_exact_internal_exon"]+=1
                continue
            audit["eligible_exon"]+=1
            plus=s=="+"
            donor=hi if plus else lo-1
            acceptor=lo-1 if plus else hi
            # Keep the assayed exon only. Both motifs do not overlap in this set.
            hits=[]
            for side,cut in enumerate((donor,acceptor)):
                j=p-cut-1 if plus else cut-p
                pre,post=(20,3) if side else (3,6)
                if -pre<=j<post:hits.append((side,cut,j,pre,post))
            if len(hits)!=1:
                audit["outside_or_ambiguous"]+=1
                continue
            side,cut,j,pre,post=hits[0]
            motif=windows[1-side][25-pre:25+post]
            refbase,altbase=r["ref_allele"],r["alt_allele"]
            a0,b0=(refbase,altbase) if plus else (rc(refbase),rc(altbase))
            ix=pre+j
            if not(len(a0)==len(b0)==1 and a0 in BASES and b0 in BASES and a0!=b0 and motif[ix]==a0):
                audit["allele_mismatch"]+=1
                continue
            mut=motif[:ix]+b0+motif[ix+1:]
            z=(cut-start if plus else end-cut)-pre
            if (r["natural_seq"][z:z+len(motif)]!=motif or r["original_seq"][z:z+len(mut)]!=mut or end-start!=len(r["natural_seq"])):
                audit["context_mismatch"]+=1
                continue
            weights=ref["pwm"][ch][side]["weights"]
            loss=weights[ix][a0]-weights[ix][b0]
            core=j in ((-2,-1) if side else (0,1))
            records.append((ch,p,refbase,altbase,r["ensembl_id"],y,loss,core,side,cut))
    def calculate(records):
        group,y,score,core=zip(*(r[4:8] for r in records))
        groups,grp=np.unique(group,return_inverse=True)
        y,score,core=np.array(y),np.array(score),np.array(core)
        preds=core|(score>=2)
        res=dict(n=len(y),positive=int(y.sum()),exons=len(groups),true_positive=int(sum(preds & (y==1))),
                 false_positive=int(sum(preds & (y==0))),true_negative=int(sum(~preds & (y==0))),false_negative=int(sum(~preds & (y==1))))
        rng=np.random.default_rng(1907)
        def metrics(w):
            return [roc_auc_score(y,score,sample_weight=w),average_precision_score(y,score,sample_weight=w)]
        stats=metrics(None)
        samples=[]
        for _ in range(boot):
            w=np.bincount(rng.integers(0,len(groups),len(groups)),minlength=len(groups))[grp]
            if (w*y).sum() and (w*(1-y)).sum():samples.append(metrics(w))
        for j,name in enumerate(("auroc","average_precision")):
            res[name]=round(float(stats[j]),5)
            res[name+"_95ci"]=np.round(np.percentile(np.array(samples)[:,j],[2.5,97.5]),5).tolist()
        return res
    info={"source":SOURCES["mfass.tsv"],"sha256":sha(raw/"mfass.tsv"),"label":"strong_lof","score":"negative delta bits","bootstrap_reps":boot,
          "audit":audit,"all_matched_motifs":calculate(records),"noncore_only":calculate([r for r in records if not r[7]])}
    print(json.dumps(info,indent=2))
    Path("tests/mfass.json").write_text(json.dumps(info,indent=2)+"\n")
    # Temporary cross-check file for JavaScript engine parity. No data redistributed.
    with (raw/"parity.tsv").open("w") as f:
        for r in records:print(*r,sep="\t",file=f)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--raw",type=Path,default=Path("raw"))
    check(p.parse_args().raw)
