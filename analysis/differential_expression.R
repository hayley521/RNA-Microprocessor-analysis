#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(DESeq2))
options(stringsAsFactors=FALSE)
set.seed(20261223)
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=3 || !args[1]%in%c('small','gro'))stop('Usage: Rscript differential_expression.R small|gro INPUT_ROOT OUTPUT_ROOT')
mode<-args[1];root<-normalizePath(args[2],mustWork=TRUE);out<-args[3]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
script<-normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]))
controls_config<-read.delim(file.path(dirname(script),'../config/spikein_controls.tsv'),stringsAsFactors=FALSE)
tsv<-function(x,path){dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE);write.table(x,path,sep='\t',quote=FALSE,row.names=FALSE,na='NA')}
readtsv<-function(path)read.delim(path,check.names=FALSE,stringsAsFactors=FALSE)
matrixout<-function(mat,path)tsv(data.frame(feature_id=rownames(mat),mat,check.names=FALSE),path)

model<-function(counts,meta,controls=NULL,single_spike=FALSE){
 coldata<-data.frame(time=factor(meta$time_h,levels=sort(unique(meta$time_h))),row.names=meta$sample_id)
 stopifnot(identical(colnames(counts),rownames(coldata)),all(counts>=0),all(is.finite(counts)))
 integers<-round(counts);storage.mode(integers)<-'integer'
 keep<-rowMeans(counts)>1
 if(!is.null(controls))keep[controls]<-TRUE
 dds<-DESeqDataSetFromMatrix(integers[keep,,drop=FALSE],coldata,~time)
 if(single_spike){
  stopifnot(length(controls)==1)
  exposure<-colMeans(integers[controls,,drop=FALSE]);stopifnot(all(exposure>0),all(is.finite(exposure)))
  sf<-exposure/exp(mean(log(exposure)));sizeFactors(dds)<-sf
 }else if(!is.null(controls)){
  stopifnot(length(intersect(controls,rownames(dds)))==length(controls))
  dds<-estimateSizeFactors(dds,controlGenes=which(rownames(dds)%in%controls))
 }
 dds<-DESeq(dds,quiet=TRUE)
 stopifnot(all(is.finite(sizeFactors(dds))),all(sizeFactors(dds)>0))
 list(dds=dds,raw=counts,integers=integers,keep=keep,normalized_integer=sweep(integers,2,sizeFactors(dds),'/'))
}

de<-function(fit,annotations,meta,t,eligible=NULL){
 object<-fit$dds
 if(!is.null(eligible))object<-object[rownames(object)%in%eligible,,drop=FALSE]
 res<-as.data.frame(results(object,contrast=c('time',as.character(t),'0'),alpha=.05))
 res$feature_id<-rownames(res)
 d<-merge(annotations,res,by='feature_id',all.x=TRUE,sort=FALSE)
 d<-d[match(annotations$feature_id,d$feature_id),,drop=FALSE]
 d$comparison<-paste0(meta$group[1],t,'_vs_',meta$group[1],'0')
 d$passed_prefilter<-d$feature_id%in%rownames(fit$dds)
 d$significant_nominal<-!is.na(d$pvalue)&d$pvalue<.05&abs(d$log2FoldChange)>.5
 d$significant_FDR<-!is.na(d$padj)&d$padj<.05&abs(d$log2FoldChange)>.5
 if(!is.null(eligible))d<-d[d$feature_id%in%eligible,,drop=FALSE]
 d$test_status<-ifelse(!d$passed_prefilter,'not_tested_low_counts',ifelse(is.na(d$pvalue),'P_not_available',ifelse(is.na(d$padj),'padj_not_available','P_and_padj_available')))
 d
}

export_fit<-function(fit,meta,dest,controls){
 dir.create(dest,recursive=TRUE,showWarnings=FALSE)
 matrixout(fit$raw,file.path(dest,'raw_fractional_counts.tsv'))
 matrixout(fit$integers,file.path(dest,'DESeq2_integer_counts.tsv'))
 matrixout(fit$normalized_integer,file.path(dest,'normalized_counts.tsv'))
 saveRDS(fit$dds,file.path(dest,'DESeq2_model.rds'))
 tsv(data.frame(meta,size_factor=sizeFactors(fit$dds),normalization_controls=controls),file.path(dest,'size_factors.tsv'))
}

all_results<-list();summary_rows<-list()
if(mode=='small'){
 samples<-readtsv(file.path(root,'00_metadata/smallRNA_samples.tsv'))
 stopifnot(!anyDuplicated(samples$sample_id),all(c('G','R','I')%in%samples$group))
 for(assay in c('mature','small')){
  ann<-readtsv(file.path(root,'01_reference',assay,'feature_groups.tsv'))
  rawtab<-readtsv(file.path(root,'02_smallRNA',paste0(assay,'_raw_fractional_counts.tsv')))
  utab<-readtsv(file.path(root,'02_smallRNA',paste0(assay,'_unique_group_counts.tsv')))
  stopifnot(identical(ann$feature_id,rawtab$feature_id),identical(rawtab$feature_id,utab$feature_id),!anyDuplicated(ann$feature_id))
  for(group in c('G','R','I')){
   meta<-samples[samples$group==group,,drop=FALSE]
   raw<-as.matrix(rawtab[,meta$sample_id]);storage.mode(raw)<-'numeric';rownames(raw)<-rawtab$feature_id
   uraw<-as.matrix(utab[,meta$sample_id]);storage.mode(uraw)<-'numeric';rownames(uraw)<-utab$feature_id
   stopifnot(identical(dimnames(raw),dimnames(uraw)))
   control_names<-controls_config$spikein_name[controls_config$group==group]
   control_ids<-vapply(control_names,function(nm){ids<-ann$feature_id[ann$gene_symbols==nm];stopifnot(length(ids)==1);ids},character(1))
   fit<-model(raw,meta,control_ids,single_spike=group=='G')
   unique_fit<-model(uraw,meta,control_ids,single_spike=group=='G')
   dest<-file.path(out,'02_smallRNA',assay,meta$target[1])
   export_fit(fit,meta,dest,paste(control_names,collapse=';'))
   matrixout(unique_fit$normalized_integer,file.path(dest,'unique_only_sensitivity_normalized_counts.tsv'))
   saveRDS(unique_fit$dds,file.path(dest,'unique_only_sensitivity_DESeq2_model.rds'))
   eligible<-ann$feature_id[!grepl('(^|;)spikein(;|$)',ann$gene_types)]
   sno_ids<-ann$feature_id[grepl('(^|;)(snoRNA|scaRNA)(;|$)',ann$gene_types)]
   for(t in sort(unique(meta$time_h[meta$time_h!=0]))){
    d<-de(fit,ann,meta,t,eligible);u<-de(unique_fit,ann,meta,t,eligible)
    stopifnot(identical(d$feature_id,u$feature_id))
    d$unique_only_log2FoldChange<-u$log2FoldChange;d$unique_only_pvalue<-u$pvalue;d$unique_only_padj<-u$padj
    d$unique_only_FDR_direction_support<-d$significant_FDR&u$significant_FDR&!is.na(u$log2FoldChange)&sign(d$log2FoldChange)==sign(u$log2FoldChange)
    d$unique_only_FDR_direction_support[is.na(d$unique_only_FDR_direction_support)]<-FALSE
    prefix<-paste0(group,t,'_vs_',group,'0')
    tsv(d,file.path(dest,paste0(prefix,'_complete.tsv')))
    tsv(d[d$significant_FDR,,drop=FALSE],file.path(dest,paste0(prefix,'_FDR_significant.tsv')))
    tsv(d[d$significant_nominal,,drop=FALSE],file.path(dest,paste0(prefix,'_nominal_significant.tsv')))
    tsv(u,file.path(dest,paste0(prefix,'_unique_only_sensitivity_complete.tsv')))
    if(assay=='small')tsv(d[d$feature_id%in%sno_ids,,drop=FALSE],file.path(dest,paste0(prefix,'_sno_sca_complete.tsv')))
    all_results[[paste(assay,group,t)]]<-cbind(assay=assay,target=meta$target[1],d)
    summary_rows[[paste(assay,group,t)]]<-data.frame(assay=assay,target=meta$target[1],comparison=prefix,features_tested=sum(!is.na(d$pvalue)),BH_tests=sum(!is.na(d$padj)),FDR_up=sum(d$significant_FDR&d$log2FoldChange>0),FDR_down=sum(d$significant_FDR&d$log2FoldChange<0))
   }
  }
 }
 tsv(do.call(rbind,all_results),file.path(out,'02_smallRNA/all_assays_all_comparisons_complete.tsv'))
}else{
 meta_all<-readtsv(file.path(root,'00_metadata/samples.tsv'))
 ann<-readtsv(file.path(root,'01_reference/M25_gene_metadata.tsv'));ann$feature_id<-ann$gene_id
 tab<-read.delim(file.path(root,'02_counts/GRO_M25_gene_body_counts.txt'),comment.char='#',check.names=FALSE)
 stopifnot(identical(tab$Geneid,ann$gene_id),ncol(tab)==6+nrow(meta_all))
 counts<-as.matrix(tab[,-seq_len(6)]);storage.mode(counts)<-'numeric';rownames(counts)<-tab$Geneid
 stopifnot(identical(colnames(counts),meta_all$bam));colnames(counts)<-meta_all$sample_id
 matrixout(counts,file.path(out,'GRO_M25_raw_counts.tsv'))
 for(group in c('G','R')){
  meta<-meta_all[meta_all$group==group,,drop=FALSE];fit<-model(counts[,meta$sample_id,drop=FALSE],meta)
  dest<-file.path(out,meta$target[1]);export_fit(fit,meta,dest,'DESeq2_gene_count_size_factors')
  for(t in c(4,8,12)){
   d<-de(fit,ann,meta,t);prefix<-paste0(group,t,'_vs_',group,'0')
   tsv(d,file.path(dest,paste0(prefix,'_complete.tsv')))
   tsv(d[d$significant_FDR,,drop=FALSE],file.path(dest,paste0(prefix,'_FDR_significant.tsv')))
   tsv(d[d$significant_nominal,,drop=FALSE],file.path(dest,paste0(prefix,'_nominal_significant.tsv')))
   all_results[[prefix]]<-d
   summary_rows[[prefix]]<-data.frame(assay='GROseq',target=meta$target[1],comparison=prefix,features_tested=sum(!is.na(d$pvalue)),BH_tests=sum(!is.na(d$padj)),FDR_up=sum(d$significant_FDR&d$log2FoldChange>0),FDR_down=sum(d$significant_FDR&d$log2FoldChange<0))
  }
 }
 tsv(do.call(rbind,all_results),file.path(out,'GRO_all_comparisons_full_results.tsv'))
}
tsv(do.call(rbind,summary_rows),file.path(out,'differential_summary.tsv'))
capture.output(sessionInfo(),file=file.path(out,'R_sessionInfo.txt'))
writeLines('complete',file.path(out,'ANALYSIS_COMPLETE'))
