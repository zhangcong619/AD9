# AD9 | Upstream source | AD9_Stage4_8/03_Analysis/Code/Stage4_6_AD9.R
# AD9 Stage 4.6   |   independent microglial state validation   |   2026-12-22
# Run: source("E:/AD9/Stage4_6_AD9.R", encoding="UTF-8")
# auto: use the bundled donor aggregates when available. Standalone: download and rebuild.
# For a fresh full pipeline: Sys.setenv(AD9_STAGE46_MODE="full")
# For a base-R replay: Sys.setenv(AD9_STAGE46_MODE="quick")
# The full build is self contained. Files called sel and mitmarker are original TSVs.
local({
base46 <- Sys.getenv("AD9_ROOT", "E:/AD9/")
if(!dir.exists(base46))dir.create(base46,recursive=TRUE,showWarnings=FALSE)
stopifnot(dir.exists(base46))
base46 <- normalizePath(base46,winslash="/",mustWork=TRUE)
home46 <- file.path(base46,"AD9_Stage4_6")
bundled <- file.path(home46,"Data","Stage46_aggregates.rds")
mode <- tolower(Sys.getenv("AD9_STAGE46_MODE","auto"))
if(mode=="auto")mode<-if(file.exists(bundled))"quick"else"full"
stopifnot(mode%in%c("full","quick"))
raw <- file.path(home46,"Raw")
cache <- file.path(home46,"Cache_v46")
run46<-file.path(home46,"Reruns",paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",mode))
if(dir.exists(run46))run46<-tempfile(pattern="repeat_",tmpdir=dirname(run46))
out<-file.path(run46,"Results");figdir<-file.path(run46,"Figures")
for(d0 in c(out,figdir))dir.create(d0,recursive=TRUE,showWarnings=FALSE)
message("Stage 4.6   ",mode,"   ",run46)
set.seed(4601)
options46<-options(timeout=max(14400,getOption("timeout")),repos=c(CRAN="https://cloud.r-project.org"))
on.exit(options(options46),add=TRUE)
if(mode=="full"){
 for(d0 in c(raw,cache))dir.create(d0,recursive=TRUE,showWarnings=FALSE)
 cran<-c("Matrix","hdf5r","BiocManager")
 if(!requireNamespace("edgeR",quietly=TRUE)) {
   if(!requireNamespace("BiocManager",quietly=TRUE))install.packages("BiocManager")
   BiocManager::install("edgeR",ask=FALSE,update=FALSE)
 }
 for(p0 in c("Matrix","hdf5r"))if(!requireNamespace(p0,quietly=TRUE))install.packages(p0)
 suppressPackageStartupMessages({library(Matrix);library(edgeR);library(hdf5r)})
}
# Confirm byte count and checksum after an atomic partial download. Existing raw files are never overwritten.
fetch46 <- function(tab) {
 for(i in seq_len(nrow(tab))){
   f<-file.path(raw,tab$name[i])
   good<-function(fn) file.exists(fn)&&isTRUE(file.size(fn)==tab$bytes[i])&&
                isTRUE(tolower(unname(tools::md5sum(fn)))==tab$md5[i])
   if(file.exists(f)){
     if(good(f))next
     stop("Checksum mismatch. Move the old file out of the Raw directory before rerunning: ",f)
   }
   for(attempt in 1:3){
     dest<-tempfile(pattern="fetch_",tmpdir=raw)
     status<-try(download.file(tab$url[i],dest,mode="wb",method="libcurl",quiet=FALSE),silent=TRUE)
     if(!inherits(status,"try-error")&&isTRUE(status==0)&&good(dest)){
       stopifnot(file.rename(dest,f));break
     }
     if(file.exists(dest))unlink(dest)
     Sys.sleep(2*attempt)
   }
   if(!file.exists(f))stop("Download or checksum failure. Source: ",tab$url[i])
 }
}


sources<-data.frame(name=c("ROSMAP.ImmuneCells.6regions.snRNAseq.counts.rds","sel","mitmarker","full.h5ad","GSE174367_snRNA-seq_cell_meta.csv.gz","GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5"),bytes=as.numeric(c("631599535","24521938","166270","3271409777","435170","273975534")),md5=c("5ef72c7907516752793fdd93ba340b95","916079c0070dd03879dc866780f1bafa","7ba5024d4524e9dcc28ddcd1f1f1f8ae","569024638467552414d5b089f3acf057","1f4d6ef1a6c4070cff3c0e57f29a7cf0","ef6ca02634989e2933f010ea6d6926c5"),url=c("https://personal.broadinstitute.org/cboix/sun_victor_et_al_data/ROSMAP.ImmuneCells.6regions.snRNAseq.counts.rds?dl=0","https://personal.broadinstitute.org/cboix/sun_victor_et_al_data/ROSMAP.Microglia.6regions.seurat.harmony.selected.deidentified.metadata.txt","https://personal.broadinstitute.org/cboix/sun_victor_et_al_data/ROSMAP.Microglia.6regions.seurat.harmony.selected.clusterDEGs.txt?dl=0","https://sea-ad-single-cell-profiling.s3.amazonaws.com/Multiregion_2026/subclass_objects/SEAAD_Immune_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei.2026-06-22.h5ad","https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174367/suppl/GSE174367_snRNA-seq_cell_meta.csv.gz","https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174367/suppl/GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5"),stringsAsFactors=FALSE)

# SEA-AD CSR transposed to gene x nucleus CSC. Slab starts in hdf5r are 1-based.
slab <- function(d,i,n){
 fs <- d$get_space()
 ms <- hdf5r::H5S$new("simple",dims=n)
 on.exit({fs$close();ms$close()})
 fs$select_hyperslab(start=i,count=n)
 as.vector(d$read_low_level(fs,ms))
}
readcols <- function(g,sel,genes) {
 stopifnot(all(diff(sel)>0),!anyDuplicated(sel))
 ip <- as.numeric(g[["indptr"]][])
 idx <- g[["indices"]]; dat <- g[["data"]]
 starts <- cumsum(c(1L,diff(sel)>1L))
 blocks <- split(sel,starts)
 pieces <- list()
 for(ids in blocks) for(j in seq(1L,length(ids),by=3200L)) {
   b <- ids[j:min(j+3199L,length(ids))]
   off <- ip[b[1]]
   pp <- as.integer(c(ip[b],ip[max(b)+1])-off); n <- tail(pp,1)
   ii <- as.integer(slab(idx,off+1,n))
   vv <- as.numeric(slab(dat,off+1,n))
   stopifnot(all(is.finite(vv)),all(vv>=0),all(vv==floor(vv)),length(vv)==n)
   pieces[[length(pieces)+1L]] <- Matrix::sparseMatrix(i=ii,p=pp,x=vv,index1=FALSE,
              dims=c(length(genes),length(b)))
 }
 ans <- do.call(cbind,pieces);rownames(ans)<-make.unique(genes)
 stopifnot(ncol(ans)==length(sel),sum(genes=="NAMPT")==1)
 ans
}
readSEA <- function(region){
 h <- hdf5r::H5File$new(file.path(raw,"full.h5ad"),"r");on.exit(h$close_all())
 getv <- function(name) {
    v <- h[[paste0("obs/",name)]]
    if(inherits(v,"H5Group")){
     i <- v[["codes"]][]+1L;i[i==0L] <- NA_integer_; v[["categories"]][][i]
    } else v[]
 }
 d <- data.frame(id=getv("Donor ID"),region=getv("Brain Region"),type=getv("Supertype"),
                 adnc=getv("Overall AD neuropathological Change"),cog=getv("Cognitive Status"),
                 sex=getv("Sex"),age=getv("Age at Death"),pmi=getv("PMI"),method=getv("method"),
                 cohort=getv("Primary Study Name"),apoe=getv("APOE Genotype"),
                 severe=getv("Severely Affected Donor"),used=getv("Used in analysis"),
                 umi=getv("Number of UMIs"),batch=getv("batch_vendor_name"),stringsAsFactors=FALSE)
 stopifnot(length(unique(d$id))==84,nrow(d)==240651)
 # Source retained singleome libraries only. Read all local immune types to audit lineage.
 i<-which(d$region==region & d$method=="10Xv3.1" & d$used=="True")
 d<-d[i,];rownames(d)<-NULL
 x<-readcols(h[["layers/UMIs"]],i,h[["var/index"]][])
 print(table(d$type));print(summary(colSums(x)/d$umi))
 stopifnot(all(colSums(x)>0),cor(colSums(x),d$umi)>0.95)
 list(x=x,d=d)
}
readGEO <- function() {
 m<-read.csv(file.path(raw,"GSE174367_snRNA-seq_cell_meta.csv.gz"),stringsAsFactors=FALSE)
 m<-m[m$Cell.Type=="MG",]
 h<-hdf5r::H5File$new(file.path(raw,"GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5"),"r")
 on.exit(h$close_all())
 g<-h[["matrix"]];bc<-g[["barcodes"]][]
 stopifnot(!anyDuplicated(bc),!anyDuplicated(m$Barcode),nrow(m)==4126)
 ix<-match(m$Barcode,bc);stopifnot(!anyNA(ix));m<-m[order(ix),]
 x<-readcols(g,sort(ix),g[["features/name"]][])
 d<-data.frame(id=m$SampleID,region="PFC",type=m$cluster,adnc=m$Diagnosis,cog=NA_character_,
          age=m$Age,sex=ifelse(m$Sex=="F","Female","Male"),pmi=m$PMI,batch=m$Batch,cohort="GSE174367",
          severe="N",apoe=NA_character_,method="snRNA",used="True",umi=as.numeric(colSums(x)))
 stopifnot(length(unique(d$id))==18)
 list(x=x,d=d)
}
loadraw <- function(k) {
 dest<-file.path(cache,paste0(k,".rds"))
 if(!file.exists(dest)){
   z<-if(k=="GEO")readGEO()else readSEA(k)
   saveRDS(z,paste0(dest,".part"),compress="gzip");stopifnot(file.rename(paste0(dest,".part"),dest));return(z)
 }
 readRDS(dest)
}
lineage <- function(z,k) {
 gs<-c("P2RY12","CX3CR1","TMEM119","CSF1R","C1QA","C1QB","MRC1","CD163","LYVE1","F13A1","CD3D","CLDN5","MOBP","AQP4","RBFOX3")
 t<-z$d$type
 m<-t(as.matrix(z$x[gs, ,drop=FALSE]))
 u<-rowsum(m,t);a<-round(1e6*u/as.numeric(rowsum(colSums(z$x),t)),2)
 data.frame(cohort=k,state=rownames(a),n=as.vector(table(t)),a,check.names=FALSE)
}



ban <- strsplit("AADAT ACMSD AFMID APOE ATG5 ATG7 BECN1 BST1 CD36 CD38 CD68 CTSB CTSD CTSL ETNK1 FCER1G G6PD GABARAP GOT2 GPX4 GSR HAAO IDH1 IDH2 IDO1 IDO2 ITGAM ITGB2 KMO KYAT1 KYAT3 KYNU LAMP1 LAMP2 LRP1 MSR1 NADK NADK2 NADSYN1 NAMPT NAPRT NMNAT1 NMNAT2 NMNAT3 NMRK1 NMRK2 NNMT NNT NQO1 NT5E PARP1 PARP10 PARP2 PGD QPRT RAB5A RAB7A SARM1 SELENOI SIRT1 SIRT2 SIRT3 SIRT4 SIRT5 SIRT6 SIRT7 SOD2 TDO2 TFEB TREM2 TXNRD1 TXNRD2 TYROBP VPS11 VPS16 VPS18 VPS33A"," ")[[1]]
readref <- function(){
 dest<-file.path(cache,"ref.rds")
 if(file.exists(dest))return(readRDS(dest))
 d<-read.delim(file.path(raw,"sel"),row.names=1,stringsAsFactors=FALSE)
 d<-d[d$brainRegion=="PFC"&!is.na(d$subject)&d$subject!="",]
 x<-readRDS(file.path(raw,"ROSMAP.ImmuneCells.6regions.snRNAseq.counts.rds"))
 stopifnot(all(rownames(d)%in%colnames(x)),!anyDuplicated(colnames(x)))
 x<-x[,rownames(d)];gc()
 saveRDS(list(x=x,d=d),paste0(dest,".part"),compress=FALSE)
 stopifnot(file.rename(paste0(dest,".part"),dest))
 list(x=x,d=d)
}
fixfeatures <- function(refgenes) {
 h <- hdf5r::H5File$new(file.path(raw,"full.h5ad"),"r")
 sa<-h[["var/index"]][];h$close_all()
 h <- hdf5r::H5File$new(file.path(raw,"GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5"),"r")
 ge<-h[["matrix/features/name"]][];h$close_all()
 common<-Reduce(intersect,list(refgenes,sa,ge[!(duplicated(ge)|duplicated(ge,fromLast=TRUE))]))
 mk<-read.delim(file.path(raw,"mitmarker"),row.names=1,stringsAsFactors=FALSE)
 mk<-mk[mk$gene%in%common & !mk$gene%in%ban & mk$avg_log2FC>0 & !grepl("^(MT-|RPL[0-9]|RPS[0-9])",mk$gene),]
 reserve<-function(k){
    tmp<-mk$gene[mk$cluster==k]
    tmp[seq(1L,length(tmp),by=5L)]
 }
 v0<-reserve(0);v2<-reserve(2)
 f<-mk[!mk$gene%in%c(v0,v2),]
 use<-unique(unlist(lapply(split(f$gene,f$cluster),head,80L),use.names=FALSE))
 stopifnot(!any(use%in%c(v0,v2,ban)),length(use)>200,length(v0)>5,length(v2)>5)
 list(use=use,v0=v0,v2=v2)
}
makex <- function(x,F){
 # Normalize only using non-blocked and non-held-out genes.
 excluded <- intersect(rownames(x),c(ban,F$v0,F$v2))
 lib<-colSums(x)-colSums(x[excluded,,drop=FALSE])
 stopifnot(all(lib>0))
 z<-x[F$use,,drop=FALSE]
 z@x<-log1p(1e4*z@x/rep(lib,diff(z@p)))
 t(z)
}
# Accelerated proximal gradient for the standardized 12-class elastic-net logit.
# Intercepts are free. Penalty lambda*(alpha*L1+(1-alpha)/2*L2^2).
fit12 <- function(xx,y){
  n<-nrow(xx);K<-nlevels(y);p<-ncol(xx);a<-.2;lam<-.005
  z<-as.matrix(xx)
  mu<-colMeans(z);sd0<-sqrt(pmax(0,colMeans(z^2)-mu^2));sd0[sd0<1e-9]<-1
  for(j in seq_len(p)) z[,j]<-(z[,j]-mu[j])/sd0[j]
  truth<-cbind(seq_len(n),as.integer(y))
  # Shift rows before exponentiation. Cross-entropy and gradient use identical weights.
  loss<-function(eta){
    top<-do.call(pmax,lapply(seq_len(K),function(j)eta[,j]))
    a0<-exp(eta-top);den<-rowSums(a0)
    list(val=mean(top+log(den)-eta[truth]),prob=a0/den)
  }
  evalz<-function(b) sweep(z%*%b[-1,,drop=FALSE],2,b[1,],"+")
  step<-function(b,grad,tau){
    u<-b-tau*grad
    u[-1,]<-sign(u[-1,])*pmax(abs(u[-1,])-tau*lam*a,0)/(1+tau*lam*(1-a))
    u
  }
  b<-matrix(0,p+1,K);b[1,]<-log(as.numeric(table(y))/n)
  q<-b; tau<-0.2;tm<-1
  for(it in seq_len(450L)){
    e<-evalz(q);r<-loss(e)
    r$prob[truth]<-r$prob[truth]-1
    grad<-rbind(colMeans(r$prob),crossprod(z,r$prob)/n)
    tau<-min(4,tau*1.1)
    repeat{
      nb<-step(q,grad,tau)
      d<-nb-q
      if(loss(evalz(nb))$val<=r$val+sum(d*grad)+sum(d^2)/(2*tau)+1e-13)break
      tau<-tau/2;stopifnot(tau>1e-9)
    }
    err<-max(abs(d))/tau
    if(it%%25==0L)message(it,": grad ",signif(err,3)," time ",Sys.time())
    if(err<1e-5)break
    tn<-(1+sqrt(1+4*tm^2))/2
    if(sum((q-nb)*(nb-b))>0)tn<-1
    q<-if(tn==1)nb else nb+(tm-1)/tn*(nb-b)
    tm<-tn;b<-nb
  }
  stopifnot(err<1e-5)
  co<-nb
  co[-1,]<-nb[-1,]/sd0
  co[1,]<-nb[1,]-colSums(co[-1,]*mu)
  dimnames(co)<-list(c("(Intercept)",colnames(xx)),levels(y))
  attr(co,"solver")<-c(iterations=it,max_gradient_mapping=err)
  co
}

probs<-function(x,co) {
 stopifnot(identical(colnames(x),rownames(co)[-1]))
 z<-sweep(as.matrix(x%*%co[-1,]),2,co[1,],"+")
 z<-exp(z-apply(z,1,max));z/rowSums(z)
}
classify <- function(m) colnames(m)[max.col(m,ties.method="first")]
compare<-function(lab,pr){
 cm<-as.matrix(table(lab,factor(pr,levels=levels(lab))))
 data.frame(label=rownames(cm),n=rowSums(cm),predicted=colSums(cm),precision=diag(cm)/colSums(cm),
         recall=diag(cm)/rowSums(cm),F1=2*diag(cm)/(rowSums(cm)+colSums(cm)))
}
learn <- function(){
 z<-readref();x<-z$x;d<-z$d
 stopifnot(nrow(d)==66594,ncol(x)==nrow(d),length(unique(d$subject))==423,
           identical(colnames(x),rownames(d)),!anyDuplicated(rownames(x)))
 ft<-fixfeatures(rownames(x));xx<-makex(x,ft)
 y<-factor(paste0("MG",d$seurat_clusters),levels=paste0("MG",setdiff(0:12,9)))
 rm(x,z);gc()
 set.seed(4601)
 ids<-sort(unique(d$subject),method="radix")
 folds<-sample(rep(1:5,length.out=length(ids)))[match(d$subject,ids)]
 stopifnot(!anyNA(y),length(unique(folds))==5)
 message("Training set ",paste(dim(xx),collapse=" x "))
 pred<-matrix(NA_real_,nrow=nrow(xx),ncol=12,dimnames=list(NULL,levels(y)))
 trace46<-list()
 for(i in 1:5) {
    message("Held-out donor fold ",i,"  ",Sys.time())
    j<-folds==i
    stopifnot(!any(d$subject[j]%in%d$subject[!j]))
    cf<-fit12(xx[!j,],y[!j])
    trace46[[i]]<-attr(cf,"solver")
    pred[j,]<-probs(xx[j,],cf)
    print(compare(y[j],classify(pred[j,]))[c(1,3),])
 }
 predlab<-classify(pred)
 acc<-compare(y,predlab)
 print(acc)
 fit<-fit12(xx,y)
 model<-list(solvers=do.call(rbind,c(trace46,list(attr(fit,"solver")))),features=ft,coef=fit,accuracy=acc,
    confusion=as.data.frame.matrix(table(y,factor(predlab,levels=levels(y)))),
    overall=mean(y==predlab),folds=do.call(rbind,lapply(1:5,function(i) {
     j<-folds==i;data.frame(fold=i,donors=length(unique(d$subject[j])),compare(y[j],predlab[j]))})))
 saveRDS(model,file.path(cache,"model.rds"))
 saveRDS(list(pred=pred,fold=folds),file.path(cache,"oof.rds"))
 model
}



# Paired pseudobulks and masked feature-set checks
donor_meta <- function(z,k){
 d<-z$d
 if(k=="Sun"){
  d<-data.frame(id=d$subject,age=d$age_death,sex=d$msex,pmi=d$pmi,adnc=d$ADdiag3types,
      cog=NA_character_,cohort="ROSMAP",severe="N",apoe=NA_character_)
 }
 keep<-c("id","adnc","age","sex","pmi","cog","cohort","severe","apoe")
 m<-unique(d[,keep]);stopifnot(!anyDuplicated(m$id))
 m<-m[order(m$id,method="radix"),];rownames(m)<-m$id
 m$group<-if(k=="Sun")m$adnc else ifelse(m$adnc%in%c("Not AD","Low"),"Lower",m$adnc)
 m
}
gate<-function(d,group,k,s){
 y<-d$counts
 n<-min(table(as.character(group)))
 min_n<-ceiling(if(n>10)10+(n-10)*.7-1e-12 else n)
 cut<-1e7/median(d$samples$lib.size*d$samples$norm.factors)
 passed<-edgeR::filterByExpr(d,group=group,min.count=10,min.total.count=15,large.n=10,min.prop=.7)
 ok<-as.logical(passed[which(rownames(y)=="NAMPT")])
 above<-sum(edgeR::cpm(d,log=FALSE)["NAMPT",]>=cut)
 stopifnot(ok==(above>=min_n && sum(y["NAMPT",])>=15))
 data.frame(analysis=k,state=s,n=ncol(y),required=min_n,cutoff=cut,above=above,pass=ok,
            nonzero=sum(y["NAMPT",]>0),total=sum(y["NAMPT",]))
}
balance_depth <- function(id,lab,depth,seed=4622){
 # 0.25 log2 UMI bins, balanced within donor, with NAMPT excluded from depth.
 set.seed(seed);a<-rep(FALSE,length(id))
 j<-which(lab%in%c("MG0","MG2"))
 for(w in split(j,paste(id[j],floor(4*log2(pmax(depth[j],1)))))){
  l<-w[lab[w]=="MG0"];r<-w[lab[w]=="MG2"];u<-min(length(l),length(r))
  if(u>0)a[c(l[sample.int(length(l),u)],r[sample.int(length(r),u)])]<-TRUE
 }
 a
}
sparsepb<-function(x,j,lab,nm){
 x[,j,drop=FALSE]%*%Matrix::sparseMatrix(i=seq_along(j),j=match(lab[j],nm),x=1,
                     dims=c(length(j),length(nm)),dimnames=list(NULL,nm))
}
pairone <- function(z,k,lab,meta,name,minN=20,extra=NULL,fit=NULL,emit=FALSE){
 x<-z$x;d<-z$d;id<-if(k=="Sun")d$subject else d$id
 if(!is.null(extra))lab[!extra]<-"Excluded"
 nm<-rownames(meta)
 w<-table(factor(id,levels=nm),factor(lab,levels=c("MG0","MG2")))
 inc<-w[,1]>=minN & w[,2]>=minN
 ad_original<-setNames(meta$adnc,nm);meta<-meta[inc,];ii<-rownames(meta);n<-length(ii)
 message(name,"  ",n," pairs")
 fl<-data.frame(analysis=name,id=nm,n0=as.integer(w[,1]),n2=as.integer(w[,2]),adnc=unname(ad_original[nm]),pass=inc)
 if(n<2)return(list(flow=fl))
 ix<-which(id%in%ii & lab%in%c("MG0","MG2"))
 lv<-c(paste0(ii,".MG0"),paste0(ii,".MG2"))
 y<-as.matrix(sparsepb(x,ix,paste0(id,".",lab),lv))
 a<-seq_len(n);b<-a+n
 dq<-edgeR::calcNormFactors(edgeR::DGEList(y))
 gate1<-rbind(gate(dq[,a],meta$group,name,"MG0"),
              gate(dq[,b],meta$group,name,"MG2"))
 logv<-edgeR::cpm(dq,log=TRUE,prior.count=2)["NAMPT",]
 rawv<-edgeR::cpm(dq,log=TRUE,prior.count=2,normalized.lib.sizes=FALSE)["NAMPT",]
 nf<-dq$samples$norm.factors
 lib<-dq$samples$lib.size
 pr<-function(vec,cl)as.numeric(tapply(vec[ix],factor(paste0(id[ix],".",lab[ix]),levels=lv),mean)[cl])
 seen<-as.numeric(x["NAMPT",]>0)
 v<-data.frame(analysis=name,meta,n0=w[inc,1],n2=w[inc,2],lib0=lib[a],lib2=lib[b],
      nf0=nf[a],nf2=nf[b],count0=y["NAMPT",a],count2=y["NAMPT",b],
      det0=pr(seen,a),det2=pr(seen,b),log0=logv[a],log2=logv[b],delta=logv[b]-logv[a],
      raw_delta=rawv[b]-rawv[a],eligible=all(gate1$pass),row.names=NULL)
 v$depthdiff<-log2((v$lib2-v$count2)/v$n2)-log2((v$lib0-v$count0)/v$n0)
 v$nucdiff<-log2(v$n2/v$n0)
 scores<-NULL;rs<-NULL
 if(emit){
  # Reserved marker set scores use mean gene logCPM with library offsets computed without the target.
  ixg<-list(MG0=fit$features$v0,MG2=fit$features$v2)
  yy<-y[!rownames(y)%in%ban,,drop=FALSE]
  denom<-colSums(yy)
  for(g in names(ixg)){
   gs<-ixg[[g]];e<-log2(1+1e6*sweep(y[gs,,drop=FALSE],2,denom,"/"))
   dif<-e[,b,drop=FALSE]-e[,a,drop=FALSE]
   v[[paste0("held_",g)]]<-colMeans(dif)
   scores<-rbind(scores,data.frame(analysis=name,module=g,gene=gs,n=n,med_delta=apply(dif,1,median),
                          mean_delta=rowMeans(dif),pos=rowSums(dif>0)))
  }
  set.seed(4625)
  idx<-split(ix,factor(paste0(id[ix],".",lab[ix]),levels=lv))
  num<-x["NAMPT",];den<-colSums(x)
  ld<-vapply(idx,function(zj){
    s<-replicate(1000L,zj[sample.int(length(zj),20L,replace=FALSE)])
    log2((colSums(matrix(num[s],20L))+2)*1e6/(colSums(matrix(den[s],20L))+4))
  },numeric(1000L))
  dt<-ld[,b,drop=FALSE]-ld[,a,drop=FALSE]
  rs<-data.frame(analysis=name,draw=1:1000,median=apply(dt,1,median),positive=rowSums(dt>0))
 }
 list(flow=fl,donors=v,gates=gate1,markers=scores,draws=rs)
}
makecohort<-function(k,fit,skipOOF=FALSE){
 z<-if(k=="Sun")readref()else loadraw(k)
 m<-donor_meta(z,k)
 if(k=="Sun"){
  labs<-paste0("MG",z$d$seurat_clusters)
  a<-list(source=pairone(z,k,labs,m,"Sun_original"))
  if(!skipOOF)a$oof<-pairone(z,k,classify(readRDS(file.path(cache,"oof.rds"))$pred),m,"Sun_OOF")
  return(list(pairs=a))
 }
 li<-lineage(z,k)
 isok<-if(k=="GEO")rep(TRUE,nrow(z$d))else grepl("^Micro-PVM_(2|3)",z$d$type)
 xx<-makex(z$x,fit$features)
 p<-probs(xx,fit$coef);lab<-classify(p)
 cc<-apply(p,1,max)
 label<-lab;label[!isok]<-"Excluded"
 mapping<-data.frame(cohort=k,as.data.frame(table(type=z$d$type,retained=isok,pred=lab)))
 mapping<-mapping[mapping$Freq>0,]
 qc<-do.call(rbind,lapply(unique(lab[isok]),function(g){
     ix<-isok & lab==g
     data.frame(cohort=k,label=g,n=sum(ix),donors=length(unique(z$d$id[ix])),median_prob=median(cc[ix]),
                high_prob=sum(cc[ix]>=.5),median_umi=median(z$d$umi[ix]))
 }))
 x<-z$x
 message(k,": ",table(label)["MG0"]," / ",table(label)["MG2"])
 a<-list()
 a$main<-pairone(z,k,label,m,paste0(k,"_20"),fit=fit,emit=TRUE)
 a$gate50<-pairone(z,k,label,m,paste0(k,"_50"),50)
 a$conf<-pairone(z,k,label,m,paste0(k,"_conf"),extra=cc>=.5)
 a$ten<-pairone(z,k,label,m,paste0(k,"_10"),10)
 md<-balance_depth(z$d$id,label,colSums(x)-x["NAMPT",])
 a$match<-pairone(z,k,label,m,paste0(k,"_depth"),extra=md)
 broad<-if(k=="GEO")z$d$type!="MG3" else grepl("^Micro-PVM",z$d$type)
 a$broad<-pairone(z,k,lab,m,paste0(k,"_lineage"),extra=broad)
 list(pairs=a,mapping=mapping,qc=qc,lineage=li)
}



# Post hoc stability check after observing the DFC depth sensitivity.
# The first draw reproduces the original random seed. All draws repeat TMM.
recheck <- function(fit,allDFC,seeds=4622:4721) {
 z<-loadraw("DFC")
 lab<-classify(probs(makex(z$x,fit$features),fit$coef))
 lab[!grepl("^Micro-PVM_(2|3)",z$d$type)]<-"Excluded"
 id<-z$d$id;depth<-colSums(z$x)-z$x["NAMPT",]
 ii<-allDFC$pairs$match$donors$id
 b<-allDFC$pairs$main$donors
 b<-b[match(ii,b$id),];stopifnot(!anyNA(b$id))
 e0<-hc(b,"common_unmatched")
 n<-length(ii);sel<-which(id%in%ii & lab%in%c("MG0","MG2"))
 X<-z$x[,sel,drop=FALSE];rm(z);gc()
 X<-X[rowSums(X)>0,,drop=FALSE];grp<-match(paste(id[sel],lab[sel]),c(paste(ii,"MG0"),paste(ii,"MG2")))
 # Match across all eligible nuclei before selecting donors to keep the seed stream fixed.
 bins<-which(lab%in%c("MG0","MG2"))
 blk<-split(bins,paste(id[bins],floor(4*log2(pmax(depth[bins],1)))))
 v<-lapply(blk,function(w)list(w[lab[w]=="MG0"],w[lab[w]=="MG2"]))
 v<-v[sapply(v,function(a)min(lengths(a))>0)]
 one<-function(s) {
    set.seed(s)
    ok<-rep(FALSE,length(id))
    for(a in v){
     u<-min(lengths(a));l<-a[[1L]];r<-a[[2L]]
     ok[c(l[sample.int(length(l),u)],r[sample.int(length(r),u)])]<-TRUE
    }
    use<-which(ok[sel]);stopifnot(min(tabulate(grp[use],2*n))>=20)
    C<-as.matrix(X%*%Matrix::sparseMatrix(i=use,j=grp[use],x=1,dims=c(ncol(X),2*n)))
    Y<-edgeR::calcNormFactors(edgeR::DGEList(C))
    L<-Y$samples$lib.size*Y$samples$norm.factors
    d<-log2(1e6*(C["NAMPT",]+2*L/mean(L))/(L+4*L/mean(L)))
    b$delta<-tail(d,n)-head(d,n)
    if(s==4622L)stopifnot(max(abs(b$delta-allDFC$pairs$match$donors$delta))<1e-7)
    h<-hc(b,"DFC_matched")
    data.frame(seed=s,n=n,positive=sum(b$delta>0),med=median(b$delta),beta=h$estimate,L=h$L,U=h$U,p=h$p,
               common_unmatched=e0$estimate,common_p=e0$p)
 }
 do.call(rbind,lapply(seeds,function(s){if(s%%10L==2L)message(s,"  ",Sys.time());one(s)}))
}


# Structured, non-identifying intermediate objects. Public IDs do not appear in delivered results.
bindrows <- function(xs){
 xs<-Filter(function(z)!is.null(z)&&NROW(z)>0,xs)
 if(!length(xs)) return(NULL)
 keys<-unique(unlist(lapply(xs,names)))
 z<-do.call(rbind,lapply(xs,function(d){d[,setdiff(keys,names(d))]<-NA;d[,keys,drop=FALSE]}))
 rownames(z)<-NULL;z
}
compact <- function(all,model){
 norm<-function(d){
  if(is.null(d))return(NULL)
  d$id<-unname(key[d$id]);rownames(d)<-NULL;d
 }
 parts<-do.call(c,lapply(all,function(a)a$pairs))
 rr<-function(name)bindrows(lapply(parts,function(a)a[[name]]))
 mm<-function(name)bindrows(lapply(all,function(a)a[[name]]))
 d<-rr("donors");fl<-rr("flow")
 set.seed(46091);key<-character()
 for(k in c("Sun","SEA","GEO")){
   i<-if(k=="SEA")grepl("^(DFC|MTG)",fl$analysis)else startsWith(fl$analysis,k)
   ids<-sort(unique(fl$id[i]),method="radix")
   stopifnot(!any(ids%in%names(key)))
   key<-c(key,setNames(sprintf("%s%03d",k,sample.int(length(ids))),ids))
 }
 d<-norm(d);fl<-norm(fl)
 d$apoe<-ifelse(is.na(d$apoe),NA,as.integer(grepl("4",d$apoe)))
 d[d$cohort=="ROSMAP",c("age","pmi","sex")]<-NA
 list(d=d,flow=fl,gates=rr("gates"),markers=rr("markers"),draws=rr("draws"),
      map=mm("mapping"),qc=mm("qc"),lineage=mm("lineage"),model=model)
}
pairedstats<-function(d,label,allow=TRUE,B=5000L){
 n<-length(d);stopifnot(all(is.finite(d)))
 pos<-sum(d>0);neg<-sum(d<0);nt<-pos+neg
 bt<-if(nt>0)binom.test(pos,nt)else NULL
 if(!n)return(NULL)
 bc<-if(allow && n>=5)quantile(replicate(B,median(d[sample.int(n,n,replace=TRUE)])),c(.025,.975),names=FALSE)else c(NA,NA)
 qs<-quantile(d,c(.25,.5,.75),names=FALSE)
 data.frame(analysis=label,n=n,positive=pos,negative=neg,tie=n-nt,prop=if(nt)pos/nt else NA_real_,
    propL=if(nt&&allow)bt$conf.int[1]else NA_real_,propU=if(nt&&allow)bt$conf.int[2]else NA_real_,
    median=qs[2],Q1=qs[1],Q3=qs[3],bootL=bc[1],bootU=bc[2],mean=mean(d),
    sign_p=if(nt&&allow)bt$p.value else NA_real_,inference=allow)
}
hc <- function(d,name,extra="age + sex + pmi + cohort",level="High",baseline="Lower",hard=TRUE) {
 vars<-if(nchar(extra))all.vars(as.formula(paste("~",extra)))else character()
 d<-d[complete.cases(d[,c("delta","group",vars),drop=FALSE]),,drop=FALSE]
 n<-nrow(d);hi<-sum(d$group==level);lo<-sum(d$group==baseline)
 res<-data.frame(model=name,n=n,lower=lo,higher=hi,contrast=paste(level,baseline,sep=" minus "),
        adjustment=extra,estimate=NA_real_,se=NA_real_,df=NA_real_,L=NA_real_,U=NA_real_,
        p=NA_real_,max_h=NA_real_,status="unavailable")
 if(n<3||hi<1||lo<1|| (hard&&min(hi,lo)<5)){res$status<-"insufficient groups";return(res)}
 d$group<-relevel(factor(d$group),baseline)
 if(any(sapply(d[,vars,drop=FALSE],function(x)length(unique(x))<2))){res$status<-"constant covariate";return(res)}
 mod<-lm(reformulate(c("group",vars),response="delta"),data=d)
 X<-model.matrix(mod)
 if(qr(X)$rank<ncol(X)||df.residual(mod)<5L){res$status<-"low df or rank";return(res)}
 h<-hatvalues(mod);res$max_h<-max(h)
 if(max(h)>1-1e-8){res$status<-"unit leverage";return(res)}
 A<-solve(crossprod(X))
 S<-A%*%crossprod(X*(resid(mod)/(1-h)))%*%A
 j<-match(paste0("group",level),colnames(X))
 se<-sqrt(S[j,j]);df<-df.residual(mod);b<-unname(coef(mod)[j])
 ci<-b+c(-1,1)*qt(.975,df)*se
 res[,c("estimate","se","df","L","U","p")]<-list(b,se,df,ci[1],ci[2],2*pt(-abs(b/se),df))
 res$status<-"estimated"
 res
}
sameids<-function(a,b,tag){
 z<-merge(a[,c("id","delta")],b[,c("id","delta")],by="id")
 data.frame(comparison=tag,n1=nrow(a),n2=nrow(b),nBoth=nrow(z),nUnion=nrow(a)+nrow(b)-nrow(z),
    bothPositive=sum(z$delta.x>0 & z$delta.y>0),bothNegative=sum(z$delta.x<0 & z$delta.y<0),
    posOnly1=sum(z$delta.x>0 & z$delta.y<0),posOnly2=sum(z$delta.x<0 & z$delta.y>0),
    spearman=cor(z$delta.x,z$delta.y,method="spearman"))
}
analyze <- function(A,out){
 dir.create(out,showWarnings=FALSE,recursive=TRUE)
 wr<-function(d,f)write.csv(d,file.path(out,paste0(f,".csv")),row.names=FALSE,na="NA",fileEncoding="UTF-8")
 set.seed(46262026L)
 D<-A$d
 for(k in unique(D$analysis)){
  i<-D$analysis==k;v<-D[i,]
  L<-c(v$lib0*v$nf0,v$lib2*v$nf2);prior<-2*L/mean(L)
  lk<-log2(1e6*(c(v$count0,v$count2)+prior)/(L+2*prior))
  stopifnot(max(abs(lk-c(v$log0,v$log2)))<1e-7)
  D$delta[i]<-tail(lk,nrow(v))-head(lk,nrow(v))
 }
 getd<-function(k)D[D$analysis==k,]
 main<-getd("DFC_20");mt<-getd("MTG_20");g<-getd("GEO_20")
 ref<-getd("Sun_original");oof<-getd("Sun_OOF")
 stopifnot(nrow(ref)==113,sum(ref$delta>0)==96,abs(median(ref$delta)-.746052343069497)<1e-6)
 stopifnot(!anyDuplicated(paste(D$analysis,D$id)),all(D$n0>0),all(D$n2>0))
 stats<-bindrows(lapply(unique(D$analysis),function(nm){
     d<-getd(nm)
     pairedstats(d$delta,nm,all(d$eligible)&&!startsWith(nm,"GEO"))
 }))
 aux<-bindrows(lapply(c("DFC_20","MTG_20"),function(nm){
  d<-getd(nm)
  bindrows(list(pairedstats(d$raw_delta,paste0(nm,"_uncorrectedCPM")),
        pairedstats(d$det2-d$det0,paste0(nm,"_detection"))))
 }))
 # Group-specific sign frequencies are descriptive, not tests of specificity.
 bygroup<-bindrows(lapply(c("DFC_20","MTG_20","GEO_20"),function(nm){
  v<-getd(nm)
  bindrows(lapply(c("group","adnc","cog"),function(what) {
    bindrows(lapply(unique(na.omit(v[[what]])),function(w){
      x<-v$delta[which(v[[what]]==w)]
      z<-pairedstats(x,nm,allow=FALSE)
      ci<-binom.test(z$positive,z$n-z$tie)$conf.int
      data.frame(z[,1:6],strata=what,level=w,propL=ci[1],propU=ci[2],z[,9:11])
    }))
  }))
 }))
 adj<-"age + sex + pmi + cohort"
 groupmods<-list(hc(main,"DFC_primary"),hc(main,"DFC_unadjusted",""),
    hc(main,"DFC_base_no_study","age + sex + pmi"),
    hc(main,"DFC_depth_yield",paste(adj,"+ depthdiff + nucdiff")),
    hc(main,"DFC_APOE4",paste(adj,"+ apoe")),hc(main[main$severe!="Y",],"DFC_exclude_severe"),
    hc(main[main$group!="Intermediate",],"DFC_no_intermediate"),
    hc(main[main$cohort=="ACT",],"DFC_ACT","age + sex + pmi"),
    hc(main[(main$group=="High"&main$cog=="Dementia")|(main$group=="Lower"&main$cog=="No dementia"),],"DFC_concordant"),
    hc(transform(main,group=cog),"DFC_dementia",level="Dementia",baseline="No dementia"),
    hc(mt,"MTG_primary"),hc(g,"GSE174367","age + sex + pmi",level="AD",baseline="Control"))
 for(nm in c("DFC_10","DFC_50","DFC_conf","DFC_depth","DFC_lineage","MTG_depth"))groupmods<-c(groupmods,list(hc(getd(nm),nm)))
 est<-bindrows(groupmods)
 prim<-data.frame(test=c("DFC_direction","DFC_high_vs_lower"),p=c(stats$sign_p[stats$analysis=="DFC_20"],est$p[1]))
 if(!all(main$eligible))prim$p[]<-NA_real_
 prim$Holm<-p.adjust(prim$p,"holm",n=2);prim$passed<-prim$Holm<.05
 loo<-bindrows(lapply(seq_len(nrow(main)),function(i){
  t<-main[-i,];s<-hc(t,"deletion")
  data.frame(removed=main$id[i],median=median(t$delta),npositive=sum(t$delta>0),beta=s$estimate,L=s$L,U=s$U,p=s$p,status=s$status)
 }))
 overlap<-rbind(sameids(main,mt,"DFC and MTG"),sameids(ref,oof,"Source and out-of-fold"))
 flow<-A$flow
 flow$eligible<-flow$pass
 flow$pass<-NULL
 ff<-aggregate(cbind(N=rep(1,nrow(flow)),Npass=as.integer(flow$eligible),n0=flow$n0,n2=flow$n2),
    by=list(analysis=flow$analysis,group=flow$adnc),FUN=sum)
 ff$rate<-ff$Npass/ff$N
 ss<-bindrows(lapply(split(A$draws,A$draws$analysis),function(v){
 data.frame(analysis=v$analysis[1],draws=nrow(v),positive_draws=sum(v$median>0),median=median(v$median),
   lower=quantile(v$median,.025),upper=quantile(v$median,.975))
 }))
 hold<-bindrows(lapply(c("DFC_20","MTG_20","GEO_20"),function(nm){
   v<-getd(nm);m<-subset(A$markers,analysis==nm)
   data.frame(analysis=nm,n=nrow(v),MG0_expected=sum(v$held_MG0<0),MG2_expected=sum(v$held_MG2>0),
     both=sum(v$held_MG0<0&v$held_MG2>0),d0=mean(v$held_MG0),d2=mean(v$held_MG2),
     genes0=sum(m$module=="MG0"&m$mean_delta<0),genes2=sum(m$module=="MG2"&m$mean_delta>0))
 }))
 excl<-flow[flow$analysis=="DFC_20",]
 sel<-data.frame(status=c("excluded","included"),n=c(sum(!excl$eligible),sum(excl$eligible)),
             median_n0=tapply(excl$n0,excl$eligible,median),median_n2=tapply(excl$n2,excl$eligible,median))
 mr<-A$model
 est$Holm_sensitivity<-NA_real_
 est$Holm_sensitivity[-1]<-p.adjust(est$p[-1],method="holm",n=nrow(est)-1)
 wr(prim,"01_Primary");wr(stats,"02_Paired");wr(est,"03_Effect_modification");wr(bygroup,"04_Group_descriptives")
 wr(ff,"05_Flow");wr(A$gates,"06_Expression_gate");wr(hold,"07_Heldout_module_summary");wr(A$markers,"08_Heldout_genes")
 wr(mr$accuracy,"09_Reference_recovery");wr(mr$folds,"10_CV_folds");wr(data.frame(actual=rownames(mr$confusion),mr$confusion),"11_Confusion")
 wr(A$lineage,"12_Lineage_markers");wr(A$qc,"13_Assignment");wr(A$map,"14_Native_vs_mapped")
 wr(loo,"15_DFC_delete1");wr(overlap,"16_Overlap");wr(ss,"17_Draw_summary");wr(A$draws,"18_Equal_draws")
 wr(aux,"19_Alternate_outcomes");wr(D,"20_Paired_aggregates");wr(flow,"21_Eligibility")
 wr(sel,"22_Selection");wr(data.frame(gene=rownames(mr$coef),mr$coef,check.names=FALSE),"23_Model_weights")
 wr(bindrows(lapply(names(mr$features),function(j)data.frame(component=j,gene=mr$features[[j]]))),"24_Feature_roles")
 wr(data.frame(fit=c(paste0("fold",1:5),"full"),mr$solvers),"25_Convergence")
 wr(data.frame(excluded=ban),"26_Blocked_genes")
 wr(A$rematch,"27_Rematch_100")
 rr<-A$rematch
 wr(data.frame(n_draws=nrow(rr),common_beta=rr$common_unmatched[1],common_p=rr$common_p[1],
    med_draw_median=median(rr$med),pos_medians=sum(rr$med>0),min_median=min(rr$med),max_median=max(rr$med),
    median_beta=median(rr$beta),negative_beta=sum(rr$beta<0),min_beta=min(rr$beta),max_beta=max(rr$beta),
    n_nominal=sum(rr$p<.05),median_p=median(rr$p)),"28_Rematch_summary")
 wr(data.frame(overall=mr$overall,features=length(mr$features$use),nonzero=sum(rowSums(mr$coef[-1,]!=0)>0),
    blocked=length(ban),held0=length(mr$features$v0),held2=length(mr$features$v2)),"29_Mapping_summary")
 capture.output(sessionInfo(),file=file.path(out,"R_session.txt"))
 print(prim);print(est[1,]);print(hold);print(overlap)
 invisible(list(main=main,mt=mt,stats=stats,est=est,prim=prim,hold=hold,ref=ref,loo=loo,D=D))
}



plots46<-function(Z,A,figdir){
 nav<-"#173047";sl<-"#455F71";line<-"#D5E1E6";teal<-"#007E74"
 red<-"#BE4A31";blue<-"#386DA7";purple<-"#79558B";gold<-"#B1841B"
 pal<-c(Lower=teal,Intermediate=purple,High=red)
 tm<-Z$main;mt<-Z$mt;st<-Z$stats
 tx<-function(x,y,t,n=9,col=nav,b=FALSE,adj=0)
  text(x,y,t,cex=n/10,col=col,font=if(b)2 else 1,adj=c(adj,.5))
 ln<-function(x,y,u,v,c=line,w=1,ty=1)segments(x,y,u,v,col=c,lwd=w,lty=ty)
 hd<-function(x,y,a,t){tx(x,y,a,13,nav,TRUE);tx(x+17,y,t,10.8,nav,TRUE)}
 dot<-function(x,y,c,n=.75)points(x,y,pch=21,bg=c,col="white",cex=n,lwd=.6)
 ygrid<-function(yy,ticks,l,r){for(k in ticks){ln(l,yy(k),r,yy(k),if(k==0)sl else line,.8,if(k==0)2 else 1);tx(l-6,yy(k),k,8,sl,FALSE,1)}}
 fx<-function(x)x
 setup<-function(){
   par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",xpd=NA,ps=10)
   plot.new();plot.window(c(0,600),c(560,0))
   ln(10,276,590,276);ln(300,9,300,266);ln(300,287,300,551)
 }
 panel1<-function(){
   setup();hd(8,15,"a","Paired expression in frontal cortex")
   tx(10,36,"SEA-AD DFC   /   log2 CPM",9,sl)
   yy<-function(x)224-(x-3.25)*35
   ygrid(yy,4:7,38,279)
   for(j in seq_len(nrow(tm))){
    co<-if(tm$delta[j]>0)teal else red
    ln(77,yy(tm$log0[j]),238,yy(tm$log2[j]),adjustcolor(co,alpha.f=.44),1.05)
   }
   dot(rep(77,nrow(tm)),yy(tm$log0),blue,.76);dot(rep(238,nrow(tm)),yy(tm$log2),teal,.76)
   tx(77,236,"MG0-like",9,blue,TRUE,.5);tx(238,236,"MG2-like",9,teal,TRUE,.5)
   tx(150,257,sprintf("%d of %d donors had higher NAMPT in MG2-like nuclei",sum(tm$delta>0),nrow(tm)),8.7,nav,TRUE,.5)
   hd(311,15,"b","State contrast by neuropathology")
   tx(312,36,"MG2-like minus MG0-like, log2 CPM",9,sl)
   yy<-function(x)192-x*49
   ygrid(yy,c(-.5,0,1,2,3),340,587)
   for(j in 1:3){
    w<-names(pal)[j];a<-sort(tm$delta[tm$group==w]);ctr<-c(377,462,546)[j]
    jit<-rep(c(0,-7,7,-14,14,-21,21),length.out=length(a))
    dot(ctr+jit,yy(a),unname(pal[j]),.95)
    ln(ctr-22,yy(median(a)),ctr+22,yy(median(a)),nav,2.1)
    tx(ctr,236,w,8.7,pal[j],TRUE,.5)
    tx(ctr,254,sprintf("%d/%d positive",sum(a>0),length(a)),8.1,sl,FALSE,.5)
   }
   hd(8,294,"c","Direction under alternative definitions")
   tx(9,314,"Positive fraction and exact 95% interval",9,sl)
   sel<-match(c("Sun_original","Sun_OOF","DFC_20","DFC_conf","DFC_50","DFC_depth","MTG_20"),st$analysis)
   ns<-c("Original labels","Held-out labels","DFC, primary","Score >= 0.50","50 per state","Depth matched","MTG, regional")
   xp<-function(t)138+222*(t-.5)
   for(i in c(.5,.75,1)){ln(xp(i),332,xp(i),511);tx(xp(i),526,sprintf("%.2f",i),8.3,sl,FALSE,.5)}
   for(i in seq_along(ns)){
    z<-st[sel[i],];y<-345+(i-1)*26
    co<-if(i<3)blue else if(i==7)purple else teal
    tx(10,y,ns[i],8.8,if(i==3)teal else nav,i==3)
    ln(xp(z$propL),y,xp(z$propU),y,co,2.1)
    dot(xp(z$prop),y,co,1.0)
    tx(290,y,paste0(z$positive,"/",z$n),8.3,co,TRUE,1)
   }
   tx(10,546,"Rows overlap. Only DFC is the primary external test.",8.3,sl)
   hd(311,294,"d","High versus lower ADNC")
   tx(312,314,"Difference in the state contrast, log2 CPM (95% CI)",8.9,sl)
   vl<-c("DFC_primary","DFC_depth_yield","DFC_no_intermediate","DFC_ACT","DFC_concordant","DFC_depth","MTG_primary")
   namesv<-c("DFC, primary","Depth + yield","Extreme groups","ACT only","Concordant","Matched draw","MTG, regional")
   xx<-function(t)496+t*44
   for(i in -2:2){ln(xx(i),332,xx(i),511,if(i==0)sl else line,1,if(i==0)2 else 1);tx(xx(i),526,i,8.5,sl,FALSE,.5)}
   for(i in seq_along(vl)){
    z<-Z$est[match(vl[i],Z$est$model),];y<-345+(i-1)*26
    co<-if(i==7)purple else if(i==6)red else teal
    tx(312,y,namesv[i],8.8,if(i==1)teal else nav,i==1)
    if(!is.na(z$estimate)){
     ln(xx(z$L),y,xx(z$U),y,co,1.9);dot(xx(z$estimate),y,co,1)
    }
   }
   tx(312,546,"Matched draw uses seed 4622. See repeated matching.",8.3,sl)
 }
 panel2<-function(){
   setup();hd(8,15,"a","Reference label recovery")
   tx(10,36,"Donor-held-out predictions, row percentages",9,sl)
   mat<-as.matrix(A$model$confusion);mat<-100*mat/rowSums(mat)
   cols<-colorRampPalette(c("#F4F7F9","#3FA69C","#005953"))(101)
   for(i in 1:12){
    y<-65+(i-1)*14.7;tx(46,y,rownames(mat)[i],7.8,if(i%in%c(1,3))teal else nav,TRUE,1)
    tx(59+(i-1)*18.8,49,sub("MG","",colnames(mat)[i]),7.5,sl,TRUE,.5)
    for(j in 1:12){
     x<-59+(j-1)*18.8
     z<-mat[i,j];rect(x-9,y-6.9,x+9,y+6.9,col=cols[1+round(z)],border=NA)
     if(z>=5)tx(x,y,round(z),7.3,if(z>=50)"white"else nav,TRUE,.5)
    }
   }
   tx(150,253,"Columns are predicted MG labels. Values <5% omitted.",8.1,sl,FALSE,.5)
   hd(311,15,"b","Paired donor eligibility")
   tx(312,36,"DFC, at least 20 nuclei in each mapped state",9,sl)
   d<-A$flow[A$flow$analysis=="DFC_20",]
   xx<-function(x)358+log10(x+1)*73
   yy<-function(x)218-log10(x+1)*56
   for(i in c(0,5,20,100,500)){
     ln(xx(i),53,xx(i),218,if(i==20)sl else line,.8,if(i==20)2 else 1)
     ln(358,yy(i),581,yy(i),if(i==20)sl else line,.8,if(i==20)2 else 1)
     tx(351,yy(i),i,8,sl,FALSE,1);tx(xx(i),230,i,8,sl,FALSE,.5)
   }
   dot(xx(d$n0),yy(d$n2),ifelse(d$pass,teal,"#AEC0CD"),.81)
   text(316,134,"MG2-like nuclei",cex=.9,col=nav,srt=90)
   tx(470,246,"MG0-like nuclei",9,nav,TRUE,.5)
   tx(470,262,sprintf("%d/%d passed both cutoffs   /   log axes with offset 1",sum(d$pass),nrow(d)),8.1,sl,FALSE,.5)
   hd(8,294,"c","Reserved marker sets in DFC")
   tx(10,314,"Mean log2(CPM + 1) difference per donor",9,sl)
   d<-tm[order(tm$held_MG2),]
   yy<-function(x)430-x*92
   ygrid(yy,c(-1,-.5,0,.5,1),40,283)
   x<-seq(50,277,length.out=nrow(d))
   ln(x,yy(d$held_MG0),x,yy(d$held_MG2),"#AAB8C2",1.0)
   dot(x,yy(d$held_MG0),blue,.7);dot(x,yy(d$held_MG2),teal,.7)
   tx(95,341,"MG2 markers",8.1,teal,TRUE,.5);tx(205,510,"MG0 markers",8.1,blue,TRUE,.5)
   tx(153,545,"Donors ordered by the MG2 marker score difference",8.1,sl,FALSE,.5)
   hd(311,294,"d","Repeated depth matching")
   tx(312,314,"High minus lower ADNC estimates across 100 draws",9,sl)
   r<-A$rematch;idx<-order(r$beta);v<-r[idx,]
   sc<-range(c(v$L,v$U,0));sc<-c(floor(sc[1]*2),ceiling(sc[2]*2))/2
   yy<-function(x)513-167*(x-sc[1])/diff(sc)
   ygrid(yy,seq(sc[1],sc[2],.5),348,589)
   x<-seq(352,585,length.out=nrow(r))
   ln(x,yy(v$L),x,yy(v$U),"#9BC0CC",.65)
   lines(x,yy(v$beta),col=nav,lwd=2)
   j<-which(idx==1);dot(x[j],yy(v$beta[j]),red,1.1)
   tx(312,531,"Line, sorted coefficients. Vertical bars, HC3 95% CIs.",8.2,sl)
   tx(312,546,"Red, first draw. Repeated draws use the same donors.",8.2,sl)
 }
 for(i in 1:2){
   name<-c("Figure_Validation","Figure_Mapping_QC")[i];g<-list(panel1,panel2)[[i]]
   f<-file.path(figdir,name)
   pdf(paste0(f,".pdf"),width=600/72,height=560/72,useDingbats=FALSE);g();dev.off()
   if(capabilities("png")){
     png(paste0(f,".png"),width=2500,height=2333,res=300);g();dev.off()
   }
   if(capabilities("tiff")){
     tiff(paste0(f,".tif"),width=5000,height=4667,res=600,compression="lzw");g();dev.off()
   }
 }
}


if(mode=="full"){
 write.csv(sources,file.path(out,"Raw_sources.csv"),row.names=FALSE)
 fetch46(sources)
 # Only reuse the matrix cache for the fixed downloads. Refit the classifier and rebuild your paired libraries.
 mod<-learn();allco<-list()
 for(kk in c("Sun","DFC","MTG","GEO")){
  gc();allco[[kk]]<-makecohort(kk,mod);gc()
 }
 A<-compact(allco,mod)
 A$rematch<-recheck(mod,allco$DFC)
 saveRDS(A,file.path(run46,"Stage46_aggregates.rds"))
} else {
 if(!file.exists(bundled))stop("Aggregate file absent. Run in full mode or extract the complete package.")
 A<-readRDS(bundled)
}
Z<-analyze(A,out)
plots46(Z,A,figdir)
message("Complete  ",run46)
})
