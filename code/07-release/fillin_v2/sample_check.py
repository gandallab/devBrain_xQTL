
import csv, gzip, subprocess, sys
BCF='/scr1/users/gandalm/envs/pncqc/bin/bcftools'
G='/mnt/isilon/gandal_lab/globus/hoffman2_cindywen/isoform_twas/genotype/all_data/isec_R2_greater_than_3/ancestry'
vcf={'mixed':G+'/filtered.hg19.sorted.vcf.gz','eur':G+'/eur/filtered.hg19.sorted.vcf.gz','amr':G+'/amr/filtered.hg19.sorted.vcf.gz','afr':G+'/afr/filtered.hg19.sorted.vcf.gz'}
vs={k:set(subprocess.run([BCF,'query','-l',v],capture_output=True,text=True).stdout.split()) for k,v in vcf.items()}
rel=set(open(G+'/related.txt').read().split())
keep={a:set(l.split()[1] for l in open(G+f'/ancestry_list/plink_{a}.tsv')) for a in ('eur','amr','afr')}
out=open(sys.argv[2],'w'); w=csv.writer(out,delimiter='\t')
w.writerow(['qtl','panel','N','n_list','n_bed','n_cov_cols','n_vcf','list_in_bed','list_in_cov','list_in_vcf','list_in_related','fastqtl_intersection','intersection_equals_list','cov_rows','cov_nonnumeric_rows','bed_features'])
for r in csv.DictReader(open(sys.argv[1]),delimiter='\t'):
    L=set(open(r['sample_list']).read().split())
    with gzip.open(r['phenotype_bed'],'rt') as f:
        hdr=f.readline().rstrip('\n').split('\t'); nfeat=sum(1 for _ in f)
    B=set(hdr[4:])
    cl=open(r['covariates']).read().splitlines(); C=set(cl[0].split('\t')[1:])
    nonnum=[]
    for l in cl[1:]:
        f=l.split('\t')
        try: [float(x) for x in f[1:]]
        except ValueError: nonnum.append(f[0])
    V=vs[r['genotype_set']]
    I=(B&C&V)-rel
    w.writerow([r['qtl'],r['panel'],r['N'],len(L),len(B),len(C),len(V),len(L&B),len(L&C),len(L&V),len(L&rel),len(I),I==L,len(cl)-1,';'.join(nonnum),nfeat])
    out.flush()
# ancestry keep list vs VCF samples
for a in ('eur','amr','afr'): print(a,'keep',len(keep[a]),'vcf',len(vs[a]),'equal',keep[a]==vs[a])
print('mixed vcf',len(vs['mixed']))
