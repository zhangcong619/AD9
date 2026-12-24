# AD9 | Upstream source | AD9_Result4_v1/Provenance/Prepare_inputs.R
# Optional reconstruction of derived inputs from existing project archives.
# This file is NOT required to run AD9_Result4_v1.R. No original donor IDs are written.
# Put the four listed archives in E:/AD9/ or set AD9_ARCHIVES to their directory.
local({
  home <- Sys.getenv("AD9_ARCHIVES",unset="E:/AD9/")
  tmp <- tempfile("source-check-")
  dir.create(tmp)
  dest <- file.path(home,"AD9_Result4_extract",format(Sys.time(),"%Y%m%d_%H%M%S"))
  if(dir.exists(dest))stop("Use a new extraction directory.")
  dir.create(dest,recursive=TRUE)
  getone <- function(zipname,end) {
    z <- if(file.exists(zipname)) zipname else file.path(home,zipname)
    n <- unzip(z,list=TRUE)$Name
    v <- n[endsWith(n,end)]
    stopifnot(length(v)==1L)
    unzip(z,files=v,exdir=tmp,junkpaths=TRUE,overwrite=TRUE)
    file.path(tmp,basename(end))
  }
  tab <- function(file) read.csv(file,fileEncoding="UTF-8-BOM",stringsAsFactors=FALSE,check.names=FALSE)
  savein <- function(tab,fn) write.csv(tab,file.path(dest,fn),row.names=FALSE,na="",fileEncoding="UTF-8")
  sun <- function(file) tab(getone("14_Result1_Sun_PFC_v3.1.zip",paste0("/Local/",file,".csv")))
  for(nm in c("ROSMAP_NAMPT.csv","Paired_18_counts.csv","23_oof_selection.csv")){
    raw <- getone("AD9_Result3_v2.zip",paste0("/Inputs/",nm))
    stopifnot(file.copy(raw,file.path(dest,nm)))
  }
  d <- tab(file.path(dest,"ROSMAP_NAMPT.csv"))
  p <- subset(sun("PFC_donor_counts"),MG0>=20 & MG2>=20)
  b <- sun("PFC_batch_fractions")
  u <- sun("TMM_MIN20")
  total <- function(i) u$total[match(paste0(p$subject_id,"@MG",i),u$library)]
  keys <- paste(total(0),total(2),p$MG0,p$MG2,p$diagnosis)
  ix <- match(paste(d$lib0,d$lib2,d$n0,d$n2,d$group),keys)
  stopifnot(!anyDuplicated(keys),!anyNA(ix),!anyDuplicated(ix),length(ix)==113L,nrow(p)==113L)
  p <- p[ix,]
  fr <- as.matrix(xtabs(Freq~subject_id+Var2,b))[as.character(p$subject_id),,drop=FALSE]
  stopifnot(max(abs(rowSums(fr)-1))<1e-8, sum(colSums(fr)>0)==14L)
  # All nuisance terms are retained as a basis for their column space.
  # The rotation prevents direct inclusion of age, sex, PMI and processing batch columns.
  # This is coded research data and is not a formal guarantee of anonymity.
  z <- cbind(model.matrix(~age+sex+pmi,p),fr)
  qr0 <- qr(z,tol=1e-8)
  stopifnot(qr0$rank==17L)
  q <- qr.Q(qr0)[,2:17]
  i <- 1:16
  mix <- outer(i-.5,i-1,function(x,y)cos(pi*x*y/16))*sqrt(2/16)
  mix[,1]<-1/4
  Q <- q %*% mix
  colnames(Q)<-sprintf("Z%02d",i)
  stopifnot(max(abs(crossprod(Q)-diag(16)))<1e-8)
  savein(data.frame(id=d$id,Q),"PFC_adjustment_basis.csv")
  ext <- function(end) tab(getone("AD9_Stage4_8.zip",paste0("/External/Results/",end,".csv")))
  a <- subset(ext("20_Paired_aggregates"),analysis%in%c("DFC_20","MTG_20"),
              select=c(analysis,id,n0,n2,lib0,lib2,nf0,nf2,count0,count2,delta,held_MG0,held_MG2))
  e <- subset(ext("21_Eligibility"),analysis=="DFC_20",select=c(id,n0,n2,adnc,eligible))
  savein(a,"SEA_paired.csv")
  savein(e,"SEA_DFC_yield.csv")
  s <- getone("AD9_Stage4_9.zip","/01_Submission/Supplementary_Data_1.zip")
  names1 <- unzip(s,list=TRUE)$Name
  for(fn in names1[grepl("(^|/)(Table_S(1|4|8|28|29|30|31|43|45|47|48|49|54|65)_|PFC_equal_yield|PFC_paired_bootstrap[.])",names1)]){
    stopifnot(file.copy(getone(s,fn),file.path(dest,basename(fn))))
  }
  message("Independent extraction completed at ",dest)
  unlink(tmp,recursive=TRUE)
})
