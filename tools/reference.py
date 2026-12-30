"""Build the offline human MANE Select reference. Run from the project root."""
from pathlib import Path
from collections import defaultdict, Counter
import json, gzip, base64, csv, hashlib, argparse, re, math, urllib.request, shutil
from urllib.parse import unquote

R = 25
CHRS = [str(i) for i in range(1,23)] + ["X","Y"]
MANE = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.4/MANE.GRCh38.v1.4."
UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/"
SOURCES = {"mane.txt.gz": MANE+"summary.txt.gz","mane.gff.gz": MANE+"refseq_genomic.gff.gz",
           **{f"chr{ch}.fa.gz":UCSC+f"chr{ch}.fa.gz" for ch in CHRS}}
RC = bytes.maketrans(b"ACGTN",b"TGCAN")
BASES = "ACGT"

def fetch(raw, sources):
    raw.mkdir(exist_ok=True,parents=True)
    for key, url in sources.items():
        dest = raw/key
        if not dest.exists():
            print("Downloading",key,flush=True)
            temp = dest.with_suffix(".part")
            with urllib.request.urlopen(url,timeout=180) as r, temp.open("wb") as f:
                shutil.copyfileobj(r,f)
            temp.replace(dest)

def sha(p):
    with p.open("rb") as f:
        h=hashlib.sha256()
        for chunk in iter(lambda:f.read(1<<20),b""):
            h.update(chunk)
        return h.hexdigest()

def dump(obj):
    return json.dumps(obj,separators=(",",":"),ensure_ascii=True)

def read_mane(raw):
    accessions,selected,tx = {},{},defaultdict(dict)
    with gzip.open(raw/"mane.txt.gz","rt") as f:
        for row in csv.DictReader(f,delimiter="\t"):
            m=re.fullmatch(r"NC_0*(\d+)\.\d+",row["GRCh38_chr"])
            if not m or not 1<=int(m[1])<=24 or row["MANE_status"]!="MANE Select":continue
            ch=CHRS[int(m[1])-1]
            accessions[row["GRCh38_chr"]]=ch
            selected[ch,row["RefSeq_nuc"]]=row["symbol"]
    with gzip.open(raw/"mane.gff.gz","rt") as f:
        for line in f:
            if line.startswith("#"):continue
            chrom,_,kind,lo,hi,_,strand,_,attrs = line.rstrip("\n").split("\t")
            if kind not in ("exon","CDS"):continue
            ch=chrom.removeprefix("chr")
            d=dict(a.split("=",1) for a in attrs.split(";") if "=" in a)
            nm=d["Parent"].removeprefix("rna-")
            if (ch,nm) not in selected:continue
            symbol=selected[ch,nm]
            g=tx[ch].setdefault(nm,[symbol,nm,strand,[],[]])
            assert g[2]==strand
            g[3 if kind=="exon" else 4].append((int(lo),int(hi)))
    return accessions,tx,len(selected)

def counts():
    return [[Counter() for _ in range(n)] for n in [9,23]]

def genome(raw,ch):
    with gzip.open(raw/f"chr{ch}.fa.gz","rb") as f:
        assert f.readline().strip().split()[0] == (">chr"+ch).encode()
        return f.read().replace(b"\n",b"").upper()

def build(raw):
    fetch(raw,SOURCES)
    acc,tx,n=read_mane(raw)
    refs={"v":"GRCh38.p14 / MANE Select 1.4","r":R,"accessions":acc,"size":{},"shards":{},"pwm":{}}
    total,groups,stats=counts(),{},Counter()
    for ch in CHRS:
        chrom = genome(raw,ch)
        refs["size"][ch]=len(chrom)
        rows,seen,group=[],set(),counts()
        for gene,nm,strand,exons,cds in tx[ch].values():
            minus = strand=="-"
            if len(exons)<2:
                stats["single_exon"]+=1
                continue
            exons.sort(reverse=minus)
            ex=[[lo,hi,sum(max(0,min(b,hi)-max(lo,a)+1) for a,b in cds)] for lo,hi in exons]
            cuts = [(a[0]-1,b[1]) if minus else (a[1],b[0]-1) for a,b in zip(ex,ex[1:])]
            if any((1 if minus else -1)*(d-a)<2 for d,a in cuts):
                stats["invalid_introns"]+=1
                continue
            windows=[]
            for donor,acceptor in cuts:
                for side,cut in enumerate((donor,acceptor)):
                    s=chrom[cut-R:cut+R]
                    if minus:s=s[::-1].translate(RC)
                    assert len(s)==R*2
                    w=s.decode()
                    windows.append(w)
                    motif=w[R-20:R+3] if side else w[R-3:R+6]
                    k=(cut,strand,side)
                    if k in seen or not set(motif)<=set(BASES):continue
                    seen.add(k)
                    for j,b in enumerate(motif):
                        group[side][j][b]+=1
                        total[side][j][b]+=1
            rows.append([gene,nm,strand,ex,"".join(windows)])
            stats["transcripts"]+=1
            stats["introns"]+=len(cuts)
        groups[ch]=group
        refs["shards"][ch]=base64.b64encode(gzip.compress(dump(rows).encode(),compresslevel=6,mtime=0)).decode()
        print("chr"+ch,len(rows),"transcripts",flush=True)
        del chrom
    for ch,group in groups.items():
        model=[]
        for side in [0,1]:
            weights=[]
            for bg,local in zip(total[side],group[side]):
                freq=bg-local
                weights.append({b:round(math.log2(4*(freq[b]+.5)/(sum(freq.values())+2)),9) for b in BASES})
            model.append({"weights":weights,"n":sum(freq.values())})
        refs["pwm"][ch]=model
    stats["primary_select_rows"]=n
    stats["unique_donor_sites"]=sum(total[0][0].values())
    stats["unique_acceptor_sites"]=sum(total[1][0].values())
    refs["stats"]=stats
    target=Path("data/grch38.json")
    target.write_text(dump(refs))
    manifest={"release":refs["v"],"stats":stats,"sources":{k:{"url":v,"sha256":sha(raw/k)} for k,v in SOURCES.items()},"index_sha256":sha(target)}
    Path("data/manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print(stats)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--raw",type=Path,default=Path("raw"))
    build(p.parse_args().raw)
