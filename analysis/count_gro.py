#!/usr/bin/env python3
import argparse,csv,hashlib,json,re,subprocess
from pathlib import Path

def write(path,rows,fields):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,delimiter='\t');writer.writeheader();writer.writerows(rows)

def main():
    parser=argparse.ArgumentParser(description='Count single-end 5-prime GRO tags over GENCODE M25 primary-chromosome gene bodies.')
    parser.add_argument('--gtf',type=Path,required=True)
    parser.add_argument('--samples',type=Path,required=True)
    parser.add_argument('--output-root',type=Path,required=True)
    parser.add_argument('--featurecounts',default='featureCounts')
    parser.add_argument('--threads',type=int,default=8)
    parser.add_argument('--prepare-only',action='store_true')
    args=parser.parse_args();root=args.output_root
    canonical={'chr'+str(i) for i in range(1,20)}|{'chrX','chrY','chrM'}
    genes=[]
    with args.gtf.open() as stream:
        for line in stream:
            if line.startswith('#'):continue
            row=line.rstrip().split('\t')
            if row[2]!='gene' or row[0] not in canonical:continue
            attr=dict(re.findall(r'(\w+) "([^"]*)"',row[8]))
            genes.append(dict(gene_id=attr['gene_id'],gene_id_unversioned=attr['gene_id'].split('.')[0],gene_name=attr.get('gene_name',''),gene_type=attr['gene_type'],chrom=row[0],start_1based=int(row[3]),end_1based=int(row[4]),strand=row[6]))
    if not genes or len({g['gene_id'] for g in genes})!=len(genes):raise ValueError('Empty or non-unique GTF gene annotation')
    write(root/'01_reference/M25_gene_metadata.tsv',genes,list(genes[0]))
    saf=[dict(GeneID=g['gene_id'],Chr=g['chrom'],Start=g['start_1based'],End=g['end_1based'],Strand=g['strand']) for g in genes]
    saf_path=root/'01_reference/M25_primary_gene_bodies.saf'
    write(saf_path,saf,['GeneID','Chr','Start','End','Strand'])
    with args.samples.open() as stream:samples=list(csv.DictReader(stream,delimiter='\t'))
    fields=['sample_id','target','group','time_h','replicate','bam']
    if not samples or len({s['sample_id'] for s in samples})!=len(samples):raise ValueError('Sample IDs must be present and unique')
    if any(set(fields)-set(s) for s in samples):raise ValueError('Missing sample metadata columns')
    for group in ['G','R']:
        expected={(t,r) for t in [0,4,8,12] for r in [1,2]}
        actual={(int(s['time_h']),int(s['replicate'])) for s in samples if s['group']==group}
        if actual!=expected:raise ValueError(f'Incorrect {group} time/replicate mapping')
    write(root/'00_metadata/samples.tsv',[{k:s[k] for k in fields} for s in samples],fields)
    counts=root/'02_counts/GRO_M25_gene_body_counts.txt';counts.parent.mkdir(parents=True,exist_ok=True)
    command=[args.featurecounts,'-T',str(args.threads),'-F','SAF','-a',str(saf_path),'-o',str(counts),'-s','0','--primary','--read2pos','5']+[s['bam'] for s in samples]
    meta=root/'07_reproducibility';meta.mkdir(parents=True,exist_ok=True)
    (meta/'count_command.json').write_text(json.dumps(command,indent=2))
    manifest={'annotation':str(args.gtf),'annotation_sha256':hashlib.sha256(args.gtf.read_bytes()).hexdigest(),'gene_count':len(genes),'samples':len(samples),'counting':'Single-end 5-prime tags; M25 primary-chromosome gene bodies including introns; unstranded (-s 0); default exclusion of NH>1 multimappers and ambiguously overlapping genes; primary alignments only; no additional deduplication.'}
    (meta/'reference_manifest.json').write_text(json.dumps(manifest,indent=2))
    if not args.prepare_only:
        for s in samples:
            if not Path(s['bam']).is_file():raise FileNotFoundError(s['bam'])
        if counts.exists():raise FileExistsError(f'Use a fresh output directory: {counts}')
        with (meta/'featureCounts.log').open('w') as stream:subprocess.run(command,check=True,stdout=stream,stderr=subprocess.STDOUT)
        if not Path(str(counts)+'.summary').is_file():raise RuntimeError('Missing featureCounts summary')
        (root/'02_counts/COUNTS_COMPLETE').write_text('complete\n')
    print(json.dumps(manifest,indent=2))
if __name__=='__main__':main()
