
# rewrite an hg38 GT-only VCF stream to GRCh37 coordinates using a site table (id38 -> pos37); contig names without 'chr'
import sys
C=sys.argv[1]; sites=sys.argv[2]
m={}
with open(sites) as f:
    h=f.readline().rstrip('\n').split('\t'); ii=h.index('id38'); ip=h.index('pos37')
    for l in f:
        x=l.rstrip('\n').split('\t'); m[x[ii]]=x[ip]
out=sys.stdout; n=0
for l in sys.stdin:
    if l.startswith('##'):
        if l.startswith('##contig') or l.startswith('##bcftools'): continue
        out.write(l); continue
    if l.startswith('#CHROM'):
        out.write(f'##contig=<ID={C},assembly=GRCh37>\n##source=wen_fillin_2026-11-27 (merge.vcf GT, genome REF/ALT, positions lifted with GRCh38_to_GRCh37 chain)\n'); out.write(l); continue
    x=l.split('\t',5)
    p=m[x[2]]
    x[0]=C; x[1]=p
    out.write('\t'.join(x)); n+=1
sys.stderr.write(f'rewrote {n} records\n')
