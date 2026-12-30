"""Export de-identified public ClinVar sites and unaltered genomic reference intervals."""
from reference import *
CLIN = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
SVIEW = "https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?id={}&db=nuccore&report=fasta&from={}&to={}&retmode=text"
LOCI = {
 "GH1":("NC_000017.11",63750001,64050000,63917101,63918900),
 "AIP":("NC_000011.10",67350001,67650000,67483001,67491200),
 "MEN1":("NC_000011.10",64650001,64950000,64803501,64810600),
}
# Chosen to demonstrate bidirectional scoring, core loss, unchanged sites and manual review.
IDS=[15970,3623910,428001,15979,15975,15968,2675417,4835663,2735661,1035717,850757,1653000,2770879,324455]
def create(raw):
    urls={"clinvar.vcf.gz":CLIN,**{k+".fa":SVIEW.format(*v[:3]) for k,v in LOCI.items()}}
    fetch(raw,urls)
    meta={"assembly":"GRCh38.p14","sources":{k:{"url":v,"sha256":sha(raw/k)} for k,v in urls.items()},"intervals":{}}
    variants={}
    with gzip.open(raw/"clinvar.vcf.gz","rb") as f:
        for line in f:
            if line.startswith(b"##fileDate="):meta["vcf_date"]=line.strip().decode().split("=")[1]
            if line.startswith(b"#"):continue
            a=line.split(b"\t",7)
            if a[2] in targets:
                variants[int(a[2])]=b"\t".join(a[:7]+[b"."]).decode()
        assert len(variants)==len(IDS),"ClinVar releases change. A selected variant is missing."
    meta["clinvar_ids"]=IDS
    header="##fileformat=VCFv4.2\n##source=ClinVar\n##fileDate="+meta["vcf_date"]+"\n##reference=GRCh38\n##ID=<Description=\"ClinVar Variation ID\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    Path("examples/ClinVar.vcf").write_text(header+"\n".join(variants[k] for k in sorted(IDS,key=lambda k:tuple(map(int,variants[k].split("\t")[:2]))))+"\n")
    records=[]
    chroms={}
    for gene,(acc,lo,hi,start,end) in LOCI.items():
        data=(raw/(gene+".fa")).read_text().splitlines()
        assert data[0].startswith(f">{acc}:{lo}-{hi}")
        dna="".join(data[1:]).upper()
        ch=str(int(acc[3:9]))
        if ch not in chroms:chroms[ch]=genome(raw,ch)
        assert dna==chroms[ch][lo-1:hi].decode()
        seq=dna[start-lo:end-lo+1]
        records.append(f">{acc}:{start}-{end} {gene} Homo sapiens GRCh38.p14 forward")
        records.extend(seq[i:i+70] for i in range(0,len(seq),70))
        meta["intervals"][gene]={"accession":acc,"start":start,"end":end,"crosschecked_bases":len(dna)}
    for v in variants.values():
        ch,pos,_,ref=v.split("\t")[:4]
        assert chroms[ch][int(pos)-1:int(pos)-1+len(ref)].decode()==ref
    Path("examples/RefSeq.fa").write_text("\n".join(records)+"\n")
    Path("examples/sources.json").write_text(json.dumps(meta,indent=2)+"\n")

targets={str(i).encode() for i in IDS}
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--raw",type=Path,default=Path("raw"))
    create(p.parse_args().raw)
