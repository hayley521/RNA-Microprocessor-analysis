#!/usr/bin/env python3
from pathlib import Path
import argparse
import csv,json,subprocess,concurrent.futures,traceback,os,time,hashlib,math,sys,gzip,re
from collections import Counter

ROOT=None
BOWTIE='bowtie'
BUILD='bowtie-build'
CUTADAPT='cutadapt'
THREADS=2;WORKERS=8

def load(path):
 with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(path,rows,fields):
 path.parent.mkdir(parents=True,exist_ok=True)
 tmp=path.with_suffix(path.suffix+'.tmp')
 with tmp.open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
 tmp.replace(path)
def stamp():return time.strftime('%Y-%m-%d %H:%M:%S')
def execute(cmd,log):
 with log.open('w') as f:
  f.write(json.dumps(cmd)+'\n');f.flush();subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
def quantify_one(sample):
 sid=sample['sample_id'];dest=ROOT/'02_smallRNA/per_sample'/sid;dest.mkdir(parents=True,exist_ok=True)
 done=dest/'complete.json'
 if done.exists():
  previous=json.loads(done.read_text())
  if previous.get('count_algorithm')=='distinct_group_equivalence_class_v2':return previous
 print(stamp(),'START',sid,flush=True)
 clean=dest/f'{sid}.trimmed.fq';trimdone=dest/'trim_complete.json'
 if not trimdone.exists() or not clean.exists():
  tmp=dest/f'{sid}.trimmed.partial.fq'
  cmd=[CUTADAPT,'-j',str(THREADS),'-e','0.1','-q','20','-O','3','-a',sample['adapter'],'-m','15','-o',str(tmp),sample['raw_fastq']]
  execute(cmd,dest/'cutadapt.log');tmp.replace(clean);trimdone.write_text(json.dumps(dict(command=cmd)))
 trim_text=(dest/'cutadapt.log').read_text()
 trim_match=re.search(r'Reads written \(passing filters\):\s*([\d,]+)',trim_text)
 if not trim_match:raise ValueError(('Cannot recover trimmed read count',sid))
 total_trimmed=int(trim_match.group(1).replace(',',''))
 qc=dict(sample_id=sid,group=sample['group'],target=sample['target'],time_h=int(sample['time_h']),replicate=int(sample['replicate']),count_algorithm='distinct_group_equivalence_class_v2')
 for assay in ['mature','small']:
  ref=ROOT/'01_reference'/assay
  seqmap={r['reference_id']:r['feature_id'] for r in load(ref/'sequence_to_group.tsv')}
  counts=Counter();unique=Counter();readstats=Counter();eqclasses=Counter()
  # Installed Bowtie 1.0 uses a positional index. Its classic output emits mapped reads only.
  # One alignment thread preserves per-read output order; eight independent samples run concurrently.
  cmd=[BOWTIE,'-a','--best','--strata','-n','1','--seed','0','-p','1','-q',str(ref/'reference'),str(clean)]
  with (dest/f'{assay}.bowtie.log').open('w') as log:
   log.write(json.dumps(cmd)+'\n');log.flush()
   proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log,text=True,bufsize=1024*1024)
   previous=None;groups=set()
   def finish():
    if groups:
     eqclasses[tuple(sorted(groups))]+=1
   try:
    for line in proc.stdout:
     v=line.split('\t',3);qname=v[0]
     if previous is not None and qname!=previous:finish();groups=set()
     previous=qname
     groups.add(seqmap[v[2]])
    if previous is not None:finish()
   except BaseException:
    proc.kill();proc.wait();raise
   if proc.wait()!=0:raise RuntimeError(f'Bowtie failed: {sid} {assay}; see {log.name}')
  readstats['total_reads']=total_trimmed
  for group_tuple,n in eqclasses.items():
   readstats['mapped_reads']+=n
   readstats['unique_group_reads' if len(group_tuple)==1 else 'ambiguous_group_reads']+=n
   for g in group_tuple:counts[g]+=n/len(group_tuple)
   if len(group_tuple)==1:unique[group_tuple[0]]+=n
  reported=re.search(r'# reads processed:\s*(\d+)',(dest/f'{assay}.bowtie.log').read_text())
  if not reported or int(reported.group(1))!=total_trimmed:raise ValueError(('Trimmed/Bowtie read totals disagree',sid,assay,total_trimmed))
  allocated=sum(counts.values())
  if not math.isclose(allocated,readstats['mapped_reads'],rel_tol=1e-7,abs_tol=.01):raise ValueError(('Read mass not conserved',sid,assay,allocated,readstats))
  rows=[dict(feature_id=g['feature_id'],fractional_count=counts[g['feature_id']],unique_group_count=unique[g['feature_id']]) for g in load(ref/'feature_groups.tsv')]
  write(dest/f'{assay}.counts.tsv',rows,['feature_id','fractional_count','unique_group_count'])
  write(dest/f'{assay}.read_equivalence_classes.tsv',[dict(feature_groups=';'.join(k),read_count=v) for k,v in sorted(eqclasses.items())],['feature_groups','read_count'])
  for k in ['total_reads','mapped_reads','unique_group_reads','ambiguous_group_reads']:qc[f'{assay}_{k}']=readstats[k]
  qc[f'{assay}_allocated_read_mass']=allocated
  qc[f'{assay}_mapping_rate']=readstats['mapped_reads']/max(readstats['total_reads'],1)
 tmp=done.with_suffix('.tmp');tmp.write_text(json.dumps(qc,indent=2));tmp.replace(done)
 print(stamp(),'DONE',sid,qc['mature_mapping_rate'],qc['small_mapping_rate'],flush=True)
 return qc

def main():
 global ROOT,BOWTIE,BUILD,CUTADAPT,THREADS,WORKERS
 parser=argparse.ArgumentParser(description='Quantify reads by distinct sequence/annotation groups using the executed Bowtie allocation algorithm.')
 parser.add_argument('--root',type=Path,required=True)
 parser.add_argument('--bowtie',default='bowtie');parser.add_argument('--bowtie-build',default='bowtie-build')
 parser.add_argument('--cutadapt',default='cutadapt');parser.add_argument('--threads',type=int,default=2)
 parser.add_argument('--workers',type=int,default=8);parser.add_argument('--pilot',action='store_true')
 args=parser.parse_args();ROOT=args.root;BOWTIE=args.bowtie;BUILD=args.bowtie_build;CUTADAPT=args.cutadapt
 THREADS=args.threads;WORKERS=args.workers
 if THREADS<1 or WORKERS<1:parser.error('Thread and worker counts must be positive')
 for name in ['logs','02_smallRNA']:(ROOT/name).mkdir(parents=True,exist_ok=True)
 if '--pilot' not in sys.argv:
  failure=ROOT/'logs/smallRNA_failed.json'
  if failure.exists():failure.replace(ROOT/'logs/smallRNA_previous_pilot_failure.json')
  (ROOT/'logs/smallRNA_status.json').write_text(json.dumps(dict(status='running',pid=os.getpid(),time=stamp())))
 samples=load(ROOT/'00_metadata/smallRNA_samples.tsv')
 assert samples and len({s["sample_id"] for s in samples})==len(samples)
 for assay in ['mature','small']:
  ref=ROOT/'01_reference'/assay
  if not (ref/'index_complete.json').exists():
   execute([BUILD,str(ref/'reference.fa'),str(ref/'reference')],ref/'bowtie_build.log')
   (ref/'index_complete.json').write_text(json.dumps(dict(reference_sha256=hashlib.sha256((ref/'reference.fa').read_bytes()).hexdigest())))
 if '--pilot' in sys.argv:
  pilot=ROOT/'02_smallRNA/pilot_10000_reads.fq.gz'
  with gzip.open(samples[0]['raw_fastq'],'rt') as source,gzip.open(pilot,'wt') as dest:
   for i in range(40000):
    line=source.readline()
    if not line:break
    dest.write(line)
  s=dict(samples[0]);s['sample_id']='PILOT2_'+s['sample_id'];s['raw_fastq']=str(pilot)
  print(json.dumps(quantify_one(s),indent=2));return
 with concurrent.futures.ProcessPoolExecutor(max_workers=WORKERS) as pool:
  qc=list(pool.map(quantify_one,samples))
 write(ROOT/'02_smallRNA/sample_qc.tsv',qc,list(qc[0]))
 for assay in ['mature','small']:
  folders={s['sample_id']:ROOT/'02_smallRNA/per_sample'/s['sample_id'] for s in samples}
  maps={sid:{r['feature_id']:r for r in load(folder/f'{assay}.counts.tsv')} for sid,folder in folders.items()}
  features=load(ROOT/'01_reference'/assay/'feature_groups.tsv')
  for field,label in [('fractional_count','raw_fractional_counts'),('unique_group_count','unique_group_counts')]:
   rows=[dict(feature_id=g['feature_id'],**{sid:maps[sid][g['feature_id']][field] for sid in folders}) for g in features]
   write(ROOT/'02_smallRNA'/f'{assay}_{label}.tsv',rows,['feature_id']+list(folders))
 print(stamp(),'ALL_SMALLRNA_COUNTS_COMPLETE',flush=True)
 (ROOT/'02_smallRNA/analysis_complete.json').write_text(json.dumps(dict(status='counts_complete',samples=len(samples))))
 (ROOT/'logs/smallRNA_status.json').write_text(json.dumps(dict(status='complete',pid=os.getpid(),samples=len(samples),time=stamp())))
 print(stamp(),'SMALLRNA_COUNTS_COMPLETE',flush=True)

if __name__=='__main__':
 try:main()
 except Exception as e:
  if ROOT is not None and '--pilot' not in sys.argv:(ROOT/'logs/smallRNA_failed.json').write_text(json.dumps(dict(error=repr(e),traceback=traceback.format_exc(),time=stamp()),indent=2))
  traceback.print_exc();raise
