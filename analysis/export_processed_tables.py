#!/usr/bin/env python3
import argparse,hashlib,json,shutil
from pathlib import Path
import pandas as pd

def main():
    parser=argparse.ArgumentParser(description='Export final grouped small-RNA and M25 GRO results without recalculating statistics.')
    parser.add_argument('--small-root',type=Path)
    parser.add_argument('--gro-root',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if not args.small_root and not args.gro_root:parser.error('Provide --small-root and/or --gro-root')
    if args.output.exists() and any(args.output.iterdir()):raise FileExistsError('Choose a new, empty export directory')
    args.output.mkdir(parents=True,exist_ok=True);records=[]
    def emit(data,path):
        dest=args.output/path;dest.parent.mkdir(parents=True,exist_ok=True)
        data.to_csv(dest,sep='\t',index=False,na_rep='NA')
        records.append({'file':str(path),'rows':len(data),'sha256':hashlib.sha256(dest.read_bytes()).hexdigest()})
    if args.small_root:
        all_de=[];sno_de=[]
        for assay in ['mature','small']:
            reference=args.small_root/'01_reference'/assay
            ann=pd.read_csv(reference/'feature_groups.tsv',sep='\t',keep_default_na=False)
            if not ann.feature_id.is_unique:raise ValueError('Non-unique grouped feature IDs')
            for name in ['feature_groups.tsv','group_members.tsv','sequence_to_group.tsv','grouping_reasons.tsv']:
                dest=args.output/'smallRNA'/'reference'/assay/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(reference/name,dest)
            for group,target in [('G','DGCR8'),('R','DROSHA'),('I','DICER1')]:
                folder=args.small_root/'02_smallRNA'/assay/target
                for name in ['raw_fractional_counts.tsv','DESeq2_integer_counts.tsv','normalized_counts.tsv']:
                    data=pd.read_csv(folder/name,sep='\t')
                    if not data.feature_id.is_unique or set(data.feature_id)!=set(ann.feature_id):raise ValueError(f'Feature mapping mismatch: {folder/name}')
                    joined=ann.merge(data,on='feature_id',validate='one_to_one',sort=False)
                    emit(joined,Path('smallRNA')/assay/target/name)
                    if assay=='small':
                        keep=joined.gene_types.str.contains(r'(^|;)(snoRNA|scaRNA)(;|$)',regex=True)
                        emit(joined[keep],Path('S4_sno_sca')/target/name)
                factors=pd.read_csv(folder/'size_factors.tsv',sep='\t')
                if group=='G' and not factors.normalization_controls.eq('cel-miR-54-3p').all():raise ValueError('G results do not use the final cel-54-only scheme')
                emit(factors,Path('smallRNA')/assay/target/'size_factors.tsv')
                de=[]
                for file in sorted(folder.glob(f'{group}*_vs_{group}0_complete.tsv')):
                    data=pd.read_csv(file,sep='\t');de.append(data);all_de.append(data.assign(assay=assay,target=target))
                    if assay=='small':sno_de.append(data[data.gene_types.str.contains(r'(^|;)(snoRNA|scaRNA)(;|$)',regex=True)].assign(target=target))
                if not de:raise ValueError(f'No complete differential results in {folder}')
                emit(pd.concat(de,ignore_index=True),Path('smallRNA')/assay/target/'all_timepoints_complete.tsv')
        emit(pd.concat(all_de,ignore_index=True),Path('smallRNA/all_assays_all_comparisons_complete.tsv'))
        emit(pd.concat(sno_de,ignore_index=True),Path('S4_sno_sca/all_targets_all_timepoints_complete.tsv'))
    if args.gro_root:
        source=args.gro_root/'GRO_all_comparisons_full_results.tsv'
        if source.exists():data=pd.read_csv(source,sep='\t')
        else:
            files=[p for target in ['DGCR8','DROSHA'] for p in (args.gro_root/target).glob('*_complete.tsv')]
            if len(files)!=6:raise ValueError('Six full GRO comparisons are required')
            data=pd.concat([pd.read_csv(p,sep='\t') for p in sorted(files)],ignore_index=True)
        if data.groupby(['comparison','gene_id']).size().max()!=1 or data.comparison.nunique()!=6:raise ValueError('Incorrect GRO gene/comparison mapping')
        emit(data,Path('GROseq/GRO_all_comparisons_full_results.tsv'))
        for target in ['DGCR8','DROSHA']:
            for name in ['DESeq2_integer_counts.tsv','normalized_counts.tsv','size_factors.tsv']:
                emit(pd.read_csv(args.gro_root/target/name,sep='\t'),Path('GROseq')/target/name)
    (args.output/'export_manifest.json').write_text(json.dumps(records,indent=2))
    print(json.dumps({'exported_tables':len(records),'output':str(args.output)},indent=2))
if __name__=='__main__':main()
