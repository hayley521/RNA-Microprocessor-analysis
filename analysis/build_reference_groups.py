#!/usr/bin/env python3
from pathlib import Path
import argparse,csv,re,json,hashlib
from collections import defaultdict

def fasta(path):
 records=[];head=None;seq=[]
 for line in path.open():
  if line.startswith('>'):
   if head is not None:records.append((head,''.join(seq).upper().replace('U','T')))
   head=line[1:].strip();seq=[]
  else:seq.append(line.strip())
 if head is not None:records.append((head,''.join(seq).upper().replace('U','T')))
 return records
def write(path,rows,columns=None):
 with path.open('w') as f:
  w=csv.DictWriter(f,columns or list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)


def main():
 parser=argparse.ArgumentParser(description='Build the quantitative groups used by the final small-RNA analysis.')
 parser.add_argument('--output-root',type=Path,required=True)
 parser.add_argument('--mature-reference',type=Path,required=True)
 parser.add_argument('--small-reference',type=Path,required=True)
 args=parser.parse_args();root=args.output_root
 (root/'01_reference').mkdir(parents=True,exist_ok=True)
 (root/'07_reproducibility').mkdir(parents=True,exist_ok=True)
 refs={};man=[]
 spike_by_sequence={seq:head.split()[0] for head,seq in fasta(args.mature_reference) if head.startswith('cel-')}
 for assay,source in [('mature',args.mature_reference),('small',args.small_reference)]:
  recs=fasta(source);items=[]
  for head,seq in recs:
   tid=head.split()[0]
   if assay=='mature':meta=dict(original_id=tid,gene_id=tid,gene_symbol=tid,gene_type='spikein' if tid.startswith('cel-') else 'miRNA',chrom='',start=0,end=0,strand='',sequence=seq)
   else:
    attr=dict(re.findall(r'(gene|gene_biotype|gene_symbol):([^ ]+)',head));coord=re.search(r'(?:chromosome|scaffold):GRCm38:([^: ]+):(\d+):(\d+):(-?1)',head)
    if not coord:
     if seq not in spike_by_sequence or 'cel' not in tid:raise ValueError(('Missing coordinate',head))
     official=spike_by_sequence[seq]
     meta=dict(original_id=tid,gene_id=official,gene_symbol=official,gene_type='spikein',chrom='',start=0,end=0,strand='',sequence=seq)
    else:
     chrom,start,end,strand=coord.groups()
     meta=dict(original_id=tid,gene_id=attr['gene'],gene_symbol=attr.get('gene_symbol',attr['gene']),gene_type=attr['gene_biotype'],chrom=chrom,start=int(start),end=int(end),strand=strand,sequence=seq)
   items.append(meta)
  parent=list(range(len(items)))
  def find(i):
   while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
   return i
  def union(i,j):
   i,j=find(i),find(j)
   if i!=j:parent[max(i,j)]=min(i,j)
  reasons=[];byseq={};bygene={};bycoord=defaultdict(list)
  for i,v in enumerate(items):
   if v['sequence'] in byseq:union(i,byseq[v['sequence']]);reasons.append(dict(id1=v['original_id'],id2=items[byseq[v['sequence']]]['original_id'],reason='identical_full_reference_sequence'))
   else:byseq[v['sequence']]=i
   if assay=='small':
    if v['gene_id'] in bygene:union(i,bygene[v['gene_id']]);reasons.append(dict(id1=v['original_id'],id2=items[bygene[v['gene_id']]]['original_id'],reason='same_gene_ID'))
    else:bygene[v['gene_id']]=i
    if v['chrom']:bycoord[(v['chrom'],v['strand'],v['gene_type'])].append(i)
  if assay=='small':
   for indices in bycoord.values():
    indices.sort(key=lambda i:items[i]['start'])
    for n,i in enumerate(indices):
     v=items[i]
     for j in indices[n+1:]:
      w=items[j]
      if w['start']>v['end']:break
      overlap=min(v['end'],w['end'])-max(v['start'],w['start'])+1
      if overlap>=.9*min(v['end']-v['start']+1,w['end']-w['start']+1) and (v['sequence'] in w['sequence'] or w['sequence'] in v['sequence']):
       union(i,j);reasons.append(dict(id1=v['original_id'],id2=w['original_id'],reason='same_strand_nearly_coextensive_sequence_containing_annotation'))
  components=defaultdict(list)
  for i in range(len(items)):components[find(i)].append(items[i])
  groups=[];members=[];sequence_map=[];fasta_lines=[]
  for i,vs in enumerate(components.values(),1):
   gid=f'{assay.upper()}_{i:06d}';names=sorted({v['gene_symbol'] for v in vs});types=sorted({v['gene_type'] for v in vs})
   coords=sorted({f"{v['chrom']}:{v['start']}-{v['end']}:{v['strand']}" for v in vs if v['chrom']})
   groups.append(dict(feature_id=gid,gene_symbols=';'.join(names),gene_ids=';'.join(sorted({v['gene_id'] for v in vs})),gene_types=';'.join(types),source_IDs=';'.join(v['original_id'] for v in vs),coordinates=';'.join(coords),n_source_IDs=len(vs),n_unique_sequences=len({v['sequence'] for v in vs}),assignment='shared_sequence_or_redundant_annotation_group' if len(vs)>1 else 'single_reference_annotation'))
   for v in vs:members.append(dict(feature_id=gid,**v))
   for j,seq in enumerate(sorted({v['sequence'] for v in vs}),1):
    sid=f'{gid}_SEQ{j}';fasta_lines.extend([f'>{sid}',seq]);sequence_map.append(dict(reference_id=sid,feature_id=gid,sequence=seq))
  folder=root/'01_reference'/assay;folder.mkdir(exist_ok=True)
  (folder/'reference.fa').write_text('\n'.join(fasta_lines)+'\n')
  write(folder/'feature_groups.tsv',groups);write(folder/'group_members.tsv',members);write(folder/'sequence_to_group.tsv',sequence_map)
  write(folder/'grouping_reasons.tsv',reasons,['id1','id2','reason'])
  man.append(dict(assay=assay,original_reference=str(source),sha256=hashlib.sha256(source.read_bytes()).hexdigest(),original_records=len(items),feature_groups=len(groups),unique_reference_sequences=len(sequence_map),grouping_rules='mature: identical full sequence; small: same gene ID, identical full sequence, or same-strand same-biotype >=90% overlap of shorter genomic window plus exact sequence containment; distinct groups receive equal fractional read support regardless of number of annotations'))
  refs[assay]=groups


 (root/'07_reproducibility/reference_manifest.json').write_text(json.dumps(man,indent=2))
 print(json.dumps(man,indent=2))

if __name__=='__main__':main()
