library(limma)
library(edgeR)
library(data.table)
setDTthreads(2)
out <- "analysis/tissue_switches/all_switches_dec01"
meta <- fread(file.path(out,"rna_manifest.tsv"))
stopifnot(!anyDuplicated(meta$biosample))
meta[, age_order := match(sub(" .*","",stage),c("embryonic","postnatal","adult"))*1000+
  as.numeric(sub("[- ].*$","",sub("^[^ ]+ ","",stage)))]
keys <- c("tissue","assay","strain","experiment_lab")
meta[, stratum := .GRP, by=keys]
clean_run <- "--unflagged" %in% commandArgs(trailingOnly=TRUE)
flag_cols <- c("experiment_flags","portal_export_warning","portal_export_not_compliant","portal_export_error")
flagged <- Reduce("|",lapply(meta[,..flag_cols],function(x) !is.na(x) & nzchar(x)))
affected <- unique(meta$stratum[flagged])
if(clean_run) meta <- meta[!flagged & stratum %in% affected]
allres <- inventory <- markers <- list()
gene_map <- fread(file.path(out,"dtu_m21_gene_symbols.tsv"))
ids <- gene_map[symbol %in% c("Sox2","Eomes","Nes","Pax6","Dcx","Tubb3","Neurod2","Rbfox3")]
for (k in unique(meta$stratum)) {
  group <- meta[stratum==k]
  nstage <- group[, .N, by=stage]
  group <- group[stage %in% nstage[N>=2,stage]][order(age_order,biosample)]
  stages <- unique(group$stage)
  inventory[[length(inventory)+1]] <- data.table(stratum=k,meta[stratum==k,..keys][1],
      samples=nrow(group),replicated_stages=length(stages),eligible=length(stages)>=2)
  if(length(stages)<2) next
  d <- lapply(group$relative_path, function(p) fread(p,select=c("transcript_id","gene_id","expected_count","effective_length","TPM")))
  ref <- d[[1]]
  stopifnot(all(vapply(d,function(x) identical(x$transcript_id,ref$transcript_id)&&identical(x$gene_id,ref$gene_id),logical(1))))
  sel <- startsWith(ref$gene_id,"ENSMUSG") & startsWith(ref$transcript_id,"ENSMUST")
  tx <- ref[sel,.(gene=gene_id,tx=transcript_id)]
  tpm <- do.call(cbind,lapply(d,function(x)x$TPM[sel]))
  counts <- do.call(cbind,lapply(d,function(x)x$expected_count[sel]))
  eff <- do.call(cbind,lapply(d,function(x)x$effective_length[sel]))
  stopifnot(!anyDuplicated(tx$tx))
  vals <- rowsum(tpm[tx$gene %in% ids$gene,,drop=FALSE],tx$gene[tx$gene %in% ids$gene])
  for (j in seq_len(nrow(group))) markers[[length(markers)+1]] <- data.table(biosample=group$biosample[j],
     symbol=ids$symbol[match(rownames(vals),ids$gene)],tpm=vals[,j])
  avg_len <- rowMeans(eff)
  tx[, common_len := median(avg_len[.I]),by=gene]
  x <- tpm*pmax(tx$common_len,1)
  x <- sweep(x,2,colSums(counts)/colSums(x),"*")
  keep <- rowSums(counts>=10 & tpm>=1)>=2
  keep <- keep & tx$gene %in% tx[keep,.N,by=gene][N>=2,gene]
  stage <- factor(group$stage,levels=stages)
  design <- model.matrix(~0+stage)
  sex <- factor(group$sex)
  if(nlevels(sex)>1){
    adjusted <- model.matrix(~0+stage+sex)
    if(qr(adjusted)$rank==ncol(adjusted) && nrow(adjusted)>ncol(adjusted)) design <- adjusted
  }
  y <- DGEList(x[keep,,drop=FALSE],lib.size=colSums(counts),genes=tx[keep,.(gene,tx)])
  y <- calcNormFactors(y)
  v <- voom(y,design,plot=FALSE)
  cmat <- matrix(0,ncol(design),length(stages)-1)
  for(i in seq_len(ncol(cmat))) cmat[c(i,i+1),i] <- c(-1,1)
  colnames(cmat) <- paste0("c",seq_len(ncol(cmat)))
  fit <- contrasts.fit(lmFit(v,design),cmat)
  sp <- diffSplice(fit,geneid="gene",exonid="tx",robust=TRUE,verbose=FALSE)
  for(i in seq_len(ncol(cmat))) {
    z <- as.data.table(topSplice(sp,coef=i,test="simes",number=Inf,sort.by="none"))
    stopifnot(all(is.finite(z$P.Value)),!anyDuplicated(z$gene))
    z[, ':='(stratum=k,tissue=group$tissue[1],assay=group$assay[1],strain=group$strain[1],lab=group$experiment_lab[1],
       first=stages[i],last=stages[i+1],n_first=sum(stage==stages[i]),n_last=sum(stage==stages[i+1]),
       sex_adjusted=ncol(design)>length(stages))]
    allres[[length(allres)+1]] <- z
  }
  cat(k,group$tissue[1],length(stages),sum(keep),"\n");flush.console()
  rm(d,eff,counts,tpm,x,y,v,fit,sp);gc(FALSE)
}
res <- rbindlist(allres)
if(clean_run) {
    original <- fread(file.path(out,"dtu_replicate_gene_contrasts.tsv.gz"))
    common_keys <- c("stratum","gene","first","last")
    unaffected <- original[!stratum %in% affected]
    keep <- merge(original[stratum %in% affected,..common_keys],res,by=common_keys)
    comparison <- rbindlist(list(unaffected,keep),fill=TRUE)
    comparison[, clean_BH := p.adjust(P.Value,"BH")]
    pair <- merge(comparison[,c(common_keys,"clean_BH"),with=FALSE],
                  original[,c(common_keys,"global_BH"),with=FALSE],by=common_keys)
    ans <- pair[,.(tests=.N,primary_05=sum(global_BH<=.05),clean_05=sum(clean_BH<=.05),
                both_05=sum(global_BH<=.05 & clean_BH<=.05)),by=.(stratum,first,last)]
    fwrite(ans,file.path(out,"dtu_unflagged_common_tests.tsv"),sep="\t")
    quit(save="no")
}
res[, global_BH := p.adjust(P.Value,"BH")]
fwrite(res,file.path(out,"dtu_replicate_gene_contrasts.tsv.gz"),sep="\t")
fwrite(rbindlist(inventory),file.path(out,"dtu_strata.tsv"),sep="\t")
fwrite(rbindlist(markers),file.path(out,"dtu_cell_state_markers.tsv"),sep="\t")
writeLines(capture.output(sessionInfo()),file.path(out,"dtu_R_session.txt"))
