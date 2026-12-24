# Optional audit of raw ROSMAP counts against donor and state pseudobulks.
# source("E:/AD9/Raw_PFC_Check_v3.2.R",encoding="UTF-8")
# Requires original 01 and 06 data, Result 1 files, Matrix and edgeR.
local({
  root <- Sys.getenv("AD9_ROOT","E:/AD9")
  r1 <- Sys.getenv("AD9_R1_RUN",file.path(root,"14_Result1_Sun_PFC_v3.1","20261219_173735_9708"))
  readL <- function(s)read.csv(file.path(r1,"Local",paste0(s,".csv")),check.names=FALSE,fileEncoding="UTF-8-BOM")
  f <- read.csv(file.path(r1,"Share/Tables/Input_manifest.csv"))
  paths <- file.path(root,c(rep("01_Stage0_Audit",2),rep("06_Stage0_1_3_2_Final_Closure/tables",5)),f$file)
  stopifnot(nrow(f)==7L,all(file.exists(paths)),all(f$md5==unname(tools::md5sum(paths))))
  suppressPackageStartupMessages(library(Matrix))
  mm <- readRDS(paths[2])
  cc <- read.csv(paths[3],fileEncoding="UTF-8-BOM",stringsAsFactors=FALSE)
  cc <- cc[cc$brain_region=="PFC" & toupper(cc$subject_valid)=="TRUE",]
  d <- readL("PFC_donor_counts")
  key <- readL("PFC_state_library_keys")
  batches <- readL("PFC_batch_fractions")
  idx <- match(cc$cell_id,rownames(mm)); don <- match(cc$subject_id,d$subject_id)
  ii <- match(paste0(cc$subject_id,"@MG",cc$official_microglia_cluster),key$key)
  stopifnot(nrow(cc)==66594,!anyNA(idx),!anyNA(don),!anyNA(ii),!anyDuplicated(idx),!anyDuplicated(d$subject_id),
    all(mm$subject[idx]==cc$subject_id),all(mm$ADdiag3types[idx]==d$diagnosis[don]),
    all(mm$brainRegion[idx]=="PFC"),all(mm$msex[idx]==d$sex[don]),all(mm$age_death[idx]==d$age[don]),
    all(mm$pmi[idx]==d$pmi[don]),all(tabulate(don)==d$All),all(tabulate(ii)==key$nuclei))
  freq <- table(factor(cc$subject_id,levels=d$subject_id),mm$batch[idx])
  freq <- freq[,colSums(freq)>0,drop=FALSE]
  if(all(c("Var1","Var2","Freq")%in%names(batches)))B <- xtabs(Freq~Var1+Var2,batches) else {
    B <- as.matrix(batches[,-1]);rownames(B)<-batches$subject_id
  }
  stopifnot(ncol(freq)==15,max(abs(freq/d$All-B[rownames(freq),colnames(freq)]))<1e-10)
  cp <- Sys.getenv("AD9_R1_RDS",file.path(dirname(r1),"checkpoints","PFC_raw_5ef72c790751_281a4b7ad6c2.rds"))
  prev <- readRDS(cp)$state_counts
  message("Reading sparse source counts. Rebuilding donor sums without an intermediate state filter.")
  y <- readRDS(paths[1])
  stopifnot(identical(colnames(y),rownames(mm)),identical(rownames(y),rownames(prev)),identical(key$key,colnames(prev)),identical(dim(y),c(16228L,174420L)))
  total <- matrix(0,nrow(y),nrow(d),dimnames=list(rownames(y),d$subject_id))
  # Blockwise raw aggregation by donor, separately verifying all donor-state libraries.
  maxerr <- 0
  for(jj in split(seq_len(nrow(d)),ceiling(seq_len(nrow(d))/18))){
    w <- which(don%in%jj);z <- y[,idx[w],drop=FALSE]
    stopifnot(all(z@x>=0),all(z@x==floor(z@x)))
    total[,jj] <- as.matrix(z%*%sparseMatrix(i=seq_along(w),j=match(don[w],jj),x=1))
    kk <- sort(unique(ii[w]))
    rawstate <- as.matrix(z%*%sparseMatrix(i=seq_along(w),j=match(ii[w],kk),x=1))
    maxerr <- max(maxerr,max(abs(rawstate-prev[,kk,drop=FALSE])))
  }
  rm(y,mm);invisible(gc())
  alt <- t(rowsum(t(prev),factor(key$subject_id,levels=d$subject_id),reorder=TRUE))
  maxdon <- max(abs(total-alt[,colnames(total)]))
  stopifnot(maxerr==0,maxdon==0)
  filter0 <- read.csv(file.path(r1,"Share/Tables/Panel50_filterByExpr.csv"))
  res <- do.call(rbind,lapply(c(20L,50L),function(h){
    ix <- d$All>=h
    u <- total[,ix,drop=FALSE];a <- readL(paste0("TMM_MIN",h));a <- a[match(colnames(u),a$library),]
    nf <- edgeR::calcNormFactors(u,method="TMM")
    diff <- max(abs(nf-a$factor));stopifnot(all(a$total==colSums(u)),diff<1e-6)
    fk <- filter0[filter0$scope=="All" & filter0$min_nuclei==h,]
    ok <- edgeR::filterByExpr(u,group=d$diagnosis[ix],lib.size=colSums(u)*nf,min.count=10,min.total.count=15,large.n=10,min.prop=.7)
    stopifnot(identical(unname(ok[match(fk$gene,rownames(u))]),fk$pass))
    data.frame(input_hashes=7L,linked_PFC=nrow(cc),features=nrow(total),state_libraries=ncol(prev),
      all_donors=ncol(total),max_abs_state_count_error=maxerr,max_abs_donor_count_error=maxdon,
      batch_and_metadata_match=TRUE,threshold=h,donors=sum(ix),nuclei=sum(d$All[ix]),TMM_max_abs_error=diff,
      panel_pass=sum(fk$pass,na.rm=TRUE),panel_low=sum(fk$pass%in%FALSE),panel_absent=sum(is.na(fk$pass)))
  }))
  out <- file.path(root,"15_Result2_Sun_PFC_v3.2","Raw_check",paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
  stopifnot(dir.create(out,recursive=TRUE))
  write.csv(res,file.path(out,"Raw_check.csv"),row.names=FALSE)
  print(res);message("Raw check passed | ",out)
})
