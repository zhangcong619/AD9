# AD9  |  R source only  |  A05
# Local input directory: AD9_Stage5_0_5/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_5.zip
# Archive SHA-256: 0746ab687b361aecdcc20712e762b4789211f3d40c44b29e30b45ec8fa6898f7
# Original R SHA-256: c9c63e575eb737c52b2f9db257690196ad774aef22f2174bbb06c069bdb999ff
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9  | Stage 5.0.5  |  Kynurenine and NAD salvage scores, functional validation
# source("E:/AD9/Stage5_0_5_AD9.R", encoding="UTF-8")
# Standard R >= 4.3, with Cairo. Requires no network or R packages by default.
# Optional: set AD9_505_MODE=full for original atlas, GEO and screen re-aggregation and verification.
# This mode needs Matrix, hdf5r, readxl, jsonlite and edgeR. AD9_505_RAW sets the download cache.
# AD9_505_SUN may point to the extracted Sun v3.1 folder for an optional checkpoint cross-check.
# Set AD9_ROOT to change the root. No existing run directory is overwritten.
local({
main<-function(){
 old<-options(stringsAsFactors=FALSE,OutDec=".",digits=12,warn=1,scipen=0)
 on.exit(options(old),add=TRUE)
 seed0<-if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))get(".Random.seed",envir=.GlobalEnv)else NULL
 kind0<-RNGkind()
 on.exit({do.call(RNGkind,as.list(kind0))
   if(!is.null(seed0))assign(".Random.seed",seed0,envir=.GlobalEnv)
   else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)},add=TRUE)
 root<-Sys.getenv("AD9_ROOT","E:/AD9/")
 dir.create(root,showWarnings=FALSE,recursive=TRUE)
 stopifnot(dir.exists(root));root<-normalizePath(root,winslash="/")
 wd<-setwd(root);on.exit(setwd(wd),add=TRUE)
 proj<-file.path(root,"AD9_Stage5_0_5")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="aa5fa6c12889af9dd9f3cb1288dae8a1")
    stop("Input index differs from the frozen release: ", local_index, call.=FALSE)

 mf<-read.csv(file.path(I,"MD5.csv"))
 stopifnot(all(grepl("^[A-Za-z0-9_]+[.](csv|zip)$",mf$file)),!anyDuplicated(mf$file))
 bad<-which(is.na(match(mf$md5,unname(tools::md5sum(file.path(I,mf$file))))))
 if(length(bad)||!identical(mf$md5,unname(tools::md5sum(file.path(I,mf$file)))))stop("Inputs changed. Use a fresh output root.")
 out<-file.path(proj,"Rebuild",format(Sys.time(),"%Y%m%d_%H%M%S"))
 while(dir.exists(out))out<-paste0(out,"_1")
 for(n in c("Results","Figures","Report","Audit"))dir.create(file.path(out,n),recursive=TRUE)
 O<-file.path(out,"Results");Figs<-file.path(out,"Figures");audit<-file.path(out,"Audit")


 cache<-file.path(out,"Derived")

# ----- 01  base -----

words<-function(z)strsplit(z," ",fixed=TRUE)[[1]]
panel<-list(Entry=words("IDO1 IDO2 TDO2"),Kyn=words("AFMID KMO KYNU HAAO QPRT"),
 Salvage="NAMPT",PreissHandler="NAPRT",Downstream=words("NMNAT1 NMNAT2 NMNAT3 NADSYN1"),
 Other=words("ACMSD NMRK1 NMRK2 PARP1 CD38 SIRT1"), 
 Recognition=words("TREM2 TYROBP FCER1G SYK ITGAM ITGB2 MERTK AXL MSR1 CD36"),
 Lysosome=words("CTSB CTSL CTSS LAMP1 LAMP2 HEXB LGMN PSAP ATP6V1A ATP6V0D1"),
 Response=words("APOE LPL GPNMB SPP1 CD9 ITGAX CLEC7A LGALS3"),
 Background=words("RPLP0 TBP PPIA HPRT1 POLR2A YWHAZ ACTB GAPDH TUBB RPL13A"),
 Traffic=words("RAB5A RAB7A VPS35 CLTC EEA1 DNM2 RAB11A BIN1"))
genes<-unlist(panel,use.names=FALSE)
stopifnot(!anyDuplicated(genes))
mods<-c("Kyn","Recognition","Lysosome","Response","Background","Traffic")
targets<-mods[2:4]
banks<-c("Sun","HBCC","MSSM")
rd<-function(n)read.csv(file.path(I,paste0(n,".csv")),check.names=FALSE,stringsAsFactors=FALSE,na.strings=c("NA",""))
put<-function(a,n,dest=O)write.csv(a,file.path(dest,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
keep0<-function(a,n)put(a,n,cache)
join<-function(a){v<-do.call(rbind,unname(a));rownames(v)<-NULL;v}
many<-function(x,f)join(lapply(x,f))
ord<-function(x)sort(unique(x),method="radix")
un<-function(x)length(unique(x))
same<-function(a,b,tol=1e-8)isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=tol))
z<-function(v)as.numeric(scale(v))
zr<-function(v)z(rank(v))



# ----- 02  helpers -----

readV <- function(h,n) {
 v<-h[[n]]
 if(inherits(v,"H5Group")){
   i<-v[["codes"]][]+1L;i[i==0L]<-NA_integer_; v[["categories"]][][i]
 } else v[]
}
slab <- function(d,i,n){
 fs<-d$get_space();ms<-hdf5r::H5S$new("simple",dims=n)
 on.exit({fs$close();ms$close()})
 fs$select_hyperslab(start=i,count=n)
 as.vector(d$read_low_level(fs,ms))
}
# Read contiguous CSR blocks as gene-by-cell CSC. Offsets may exceed 2^31.
blk<-function(g,ng){
 ip<-as.numeric(g[["indptr"]][]);idx<-g[["indices"]];dat<-g[["data"]]
 stopifnot(ip[1]==0,all(diff(ip)>=0),tail(ip,1)==idx$dims[1],tail(ip,1)==dat$dims[1])
 function(a,b) {
   off<-ip[a];pp<-as.integer(ip[a:(b+1)]-off);n<-tail(pp,1)
   ii<-as.integer(slab(idx,off+1,n));vv<-as.numeric(slab(dat,off+1,n))
   stopifnot(all(is.finite(vv)),all(vv>=0),all(vv==floor(vv)),length(vv)==n)
   Matrix::sparseMatrix(i=ii,p=pp,x=vv,index1=FALSE,dims=c(ng,length(pp)-1))
 }
}
referenceTMM<-function(y,sel){
 if(length(sel)<2L)return(1)
 if(length(sel)<=120L)return(edgeR::calcNormFactors(as.matrix(y[,sel,drop=FALSE]),method="TMM"))
 v<-y[,sel,drop=FALSE];L<-Matrix::colSums(v);keep<-Matrix::rowSums(v)>0
 uq<-vapply(seq_along(sel),function(i)as.numeric(stats::quantile(as.numeric(v[,i])[keep],.75,names=FALSE)),numeric(1))/L
 if(stats::median(uq)<1e-20){
   sums<-vapply(seq_along(sel),function(i)sum(sqrt(v@x[seq.int(v@p[i]+1,v@p[i+1])])),numeric(1))
   ref<-which.max(sums)
 }else ref<-which.min(abs(uq-mean(uq)))
 f<-numeric(length(sel))
 for(a in seq(1L,length(sel),by=48L)){
   ix<-a:min(a+47L,length(sel))
   val<-edgeR::calcNormFactors(as.matrix(v[,c(ref,ix),drop=FALSE]),refColumn=1L,method="TMM")
   f[ix]<-val[-1L]/val[1]
 }
 f/exp(mean(log(f)))
}


# ----- 03  ref -----

# Expression-matched reference genes for a specificity diagnostic.
reference_pool<-function(Y,keys,nm,b){
 a<-rd(b);ii<-match(a$donor,keys);stopifnot(!anyNA(ii))
 use<-which(!duplicated(nm)&!duplicated(nm,fromLast=TRUE)&!is.na(nm)&nzchar(nm))
 Y<-Y[use,ii,drop=FALSE];nm<-nm[use]
 obj<-as.matrix(Y)
 mu<-log2(as.numeric(obj%*%(1e6/(a$lib*a$tmm)))/ncol(obj)+.1)
 pp<-rowMeans(obj>0)
 eligible<-which(!nm%in%genes & !grepl("^(MT-|RP[LS][0-9]|AC[0-9]|AL[0-9])",nm) & pp>0)
 kk<-many(c(panel$Kyn,"NAMPT"),function(g){
  i<-match(g,nm)
  ds<-sqrt(((mu-mu[i])/.5)^2+((pp-pp[i])/.1)^2)
  j<-eligible[order(ds[eligible],nm[eligible],method="radix")[1:50]]
  data.frame(target=g,rank=1:50,feature=nm[j],logCPM=mu[j],detect=pp[j],target_log=mu[i],target_det=pp[i],distance=ds[j])
 })
 keep0(kk,paste0(b,"_match"))
 mm<-ord(kk$feature)
 w<-data.frame(donor=a$donor,as.data.frame(t(obj[match(mm,nm),,drop=FALSE])))
 names(w)[-1]<-mm
 keep0(w,paste0(b,"_control"))
}


# ----- 04  at -----

# Public myeloid atlas. Keep the donor-level clinical restrictions of the original MSSM analysis.
ice<-function(path,catalog){
 h<-hdf5r::H5File$new(path,"r");on.exit(h$close_all())
 obs<-function(n)readV(h,paste0("obs/",n))
 id<-obs("donor_id");state<-obs("subclass");src<-obs("Source");mg<-obs("cell_type")=="microglial cell"
 b<-jsonlite::fromJSON(catalog,simplifyVector=FALSE)$datasets
 bank<-function(x)ord(unlist(b[[which(vapply(b,function(w)w$title==paste0(x,"_Cohort"),logical(1)))]]$donor_id))
 stopifnot(all((src=="M")==id%in%bank("MSSM")),all((src=="H")==id%in%bank("HBCC")))
 code<-rep(NA_character_,length(id));m<-which(src=="M"&mg)
 code[m]<-sprintf("P%04d",match(id[m],bank("MSSM")))
 # Establish donor identity independently of expression and state.
 dm<-rd("MSSM_metadata");prev<-subset(rd("P_libraries"),state=="All")
 groups<-prev$group[match(code,prev$donor)]
 matchM<-which(src=="M"&mg&groups%in%c("AD_only","Control"))
 stopifnot(all(obs("sex")[matchM]==dm$sex[match(code[matchM],dm$donor)]))
 stopifnot(all((obs("AD")[matchM]=="1.0")==(groups[matchM]=="AD_only")))
 age<-obs("development_stage");hh<-which(src=="H"&mg&grepl("^[0-9]+-year-old stage$",age))
 hh<-hh[as.numeric(sub("-year.*","",age[hh]))>=18]
 code[hh]<-sprintf("H%03d",match(id[hh],ord(id[hh])))
 sel<-sort(c(matchM,hh));nm<-readV(h,"raw/var/feature_name");ix<-match(genes,nm)
 stopifnot(!anyNA(ix),!any(genes%in%nm[duplicated(nm)]))
 ng<-length(nm);reader<-blk(h[["raw/X"]],ng)
 set.seed(50513);di<-match(code[sel],ord(code[sel]))
 half<-ave(di,di,FUN=function(x)sample(rep(1:2,length.out=length(x)),size=length(x)))
 label<-paste(code[sel],state[sel],half,sep="@");keys<-ord(label);jx<-match(keys,label)
 keys0<-ord(code[sel]);n<-tabulate(match(label,keys),nbins=length(keys))
 info<-data.frame(donor=code[sel][jx],state=state[sel][jx],half=half[jx],n=n)
 tab<-matrix(0,nrow(info),length(genes)+1);colnames(tab)<-c("lib",genes)
 Y<-Matrix::sparseMatrix(i=integer(),j=integer(),x=numeric(),dims=c(ng,length(keys0)))
 for(a in seq(1,length(id),by=3600)){
   end<-min(length(id),a+3599);q<-which(sel>=a&sel<=end);if(!length(q))next
   x<-reader(a,end)[,sel[q]-a+1,drop=FALSE]
   part<-cbind(Matrix::colSums(x),as.matrix(Matrix::t(x[ix,,drop=FALSE])))
   jj<-match(label[q],keys);u<-unique(jj);tab[u,]<-tab[u,,drop=FALSE]+rowsum(part,jj,reorder=FALSE)
   Y<-Y+x%*%Matrix::sparseMatrix(i=seq_along(q),j=di[q],x=1,dims=c(length(q),length(keys0)))
   if(a%%36000==1)message("Atlas through ",end)
 }
 t<-cbind(info,tab);stopifnot(all(t$lib>0),sum(t$n)==length(sel))
 keep0(t,"Atlas")
 tot<-rowsum(tab,info$donor,reorder=FALSE)[keys0,]
 stopifnot(same(tot[,"lib"],Matrix::colSums(Y)))
 for(b in c("HBCC","MSSM"))reference_pool(Y,keys0,nm,b)
}


# ----- 05  sun -----

sun_raw<-function(cp,dc,lk){
 d<-read.csv(dc);m<-read.csv(lk);y<-readRDS(cp)$state_counts
 ii<-match(colnames(y),m$key);m<-m[ii,];i<-match(m$subject_id,d$subject_id)
 stopifnot(!anyNA(i),all(m$key==colnames(y)),!anyDuplicated(m$key),all(genes%in%rownames(y)))
 a<-data.frame(donor=sprintf("U%03d",i),state=m$state,n=m$nuclei,lib=colSums(y),t(y[genes,]))
 keep0(a,"Sun_state")
 keys<-ord(a$donor)
 y1<-y%*%Matrix::sparseMatrix(i=seq_len(nrow(a)),j=match(a$donor,keys),x=1,dims=c(nrow(a),length(keys)))
 reference_pool(y1,keys,rownames(y),"Sun")
}


# ----- 06  ext -----

# External studies, public measurements only
ext_input<-function(dir0){
 f<-function(x)file.path(dir0,x)
 one<-function(pattern){p<-list.files(dir0,pattern,full.names=TRUE);stopifnot(length(p)==1L);p}
 tab<-function(x)read.delim(one(x),check.names=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
 cs<-function(x)read.csv(one(x),check.names=FALSE,stringsAsFactors=FALSE)
 tt<-function(x){v<-readLines(gzfile(f(paste0(x,".soft.gz"))),warn=FALSE,encoding="UTF-8");sub("^!Sample_title = ","",v[startsWith(v,"!Sample_title = ")])}
 mgi<-read.delim(f("MRK_ENSEMBL.rpt"),quote="",header=FALSE,comment.char="",fill=TRUE,stringsAsFactors=FALSE,check.names=FALSE)
 id<-sub(" .*","",mgi[[6]])
 mouse<-function(y)as.character(mgi[[2]][match(sub("[.].*$","",y),id)])
 metadata<-list()
 saveone<-function(st,v,sy,sample,group,strat=rep("all",length(sample)),sex="All",run="All",unit="TMM_CPM"){
  a<-as.matrix(v);storage.mode(a)<-"double";sy<-toupper(sy)
  stopifnot(nrow(a)==length(sy),ncol(a)==length(sample),!anyDuplicated(sample),all(is.finite(a)))
  if(unit=="TMM_CPM"){
   stopifnot(min(a)>=0,all(a==floor(a)));lib<-colSums(a);fct<-edgeR::calcNormFactors(a)
   a<-sweep(a,2,lib*fct,"/")*1e6
  }else lib<-fct<-rep(NA_real_,length(sample))
  dup<-intersect(genes,unique(sy[duplicated(sy)]))
  if(length(dup))message(st," duplicated symbols excluded: ",paste(dup,collapse=","))
  ix<-match(genes,sy);ix[genes%in%dup]<-NA_integer_
  yy<-t(a[ix,,drop=FALSE]);colnames(yy)<-genes
  d<-data.frame(study=st,sample=sample,diagnosis=group,stratum=strat,sex=sex,run=as.character(run),unit=unit,lib=lib,tmm=fct)
  metadata[[st]]<<-cbind(d,yy)
 }
 a<-tab("^GSE205803_");s<-names(a)[-1];title<-tt("205803")
 ids<-sub(".*\\[(DH[0-9]+b)\\].*","\\1",title)
 t0<-title[match(s,ids)]
 stopifnot(length(ids)==16,!anyNA(t0),all(grepl("AB42[+-]",t0)),all(grepl("Young|Old",t0)))
 saveone("GSE205803",a[-1],a[[1]],s,as.integer(grepl("AB42[+]",t0)),ifelse(startsWith(t0,"Young"),"Young","Old"),unit="TPM")
 a<-cs("^GSE165306_Bulk_counts");m<-cs("^GSE165306_Bulk_microglia")
 mm<-m[m$Genotype=="5xFAD"&m$Age%in%c(4,6)&m$Region=="Cx",]
 ix<-match(mm[[2]],names(a));stopifnot(!anyNA(ix),nrow(mm)==26,all(mm$MeXO4%in%c("+","-")))
 saveone("GSE165306",a[ix],a[[1]],mm[[2]],as.integer(mm$MeXO4=="+"),paste0("M",mm$Age),mm$Sex,mm$Run)
 a<-tab("^GSE229418_");s<-grep("^XO4[pn][0-9]+_logRPKM",names(a),value=TRUE)
 stopifnot(length(s)==9, sum(grepl("XO4p",s))==4)
 saveone("GSE229418",a[s],a$Symbol,s,as.integer(grepl("XO4p",s)),unit="logRPKM")
 a<-tab("^GSE113539_");s<-names(a)[-1]
 stopifnot(length(s)==8,all(grepl("MXNeg|MXPos",s)))
 saveone("GSE113539",a[s],mouse(a[[1]]),s,as.integer(grepl("MXPos",s)),ifelse(grepl("IL1B",s),"IL1B","Phe"))
 a<-tab("^GSE327618_");s<-grep("^5xFAD",names(a),value=TRUE)
 stopifnot(length(s)==6)
 saveone("GSE327618",a[s],mouse(a[[1]]),s,as.integer(grepl("_QA_",s)))
 a<-as.data.frame(readxl::read_excel(one("^GSE331306_")))
 s<-grep("^fpkm_(AB|KO)_",names(a),value=TRUE)
 stopifnot(length(s)==6)
 saveone("GSE331306",a[s],a$gene_symbol,s,as.integer(grepl("_KO_",s)),unit="FPKM")
 a<-cs("^GSE319445_");s<-grep("THP1@",names(a),fixed=TRUE,value=TRUE)
 dose<-sub("^.*THP1@([0-9]+).*","\\1",s)
 stopifnot(length(s)==18,all(dose%in%c("0","30","100")))
 saveone("GSE319445",a[s],a[[2]],s,as.numeric(dose)/100,substr(s,1,4))
 g<-join(metadata);stopifnot(!anyNA(g$diagnosis))
 keep0(g,"GEO")
 sc<-as.data.frame(readxl::read_excel(f("drg2.xlsx"),sheet="Supplementary Table 3",skip=2,col_names=FALSE,.name_repair="minimal"))
 names(sc)<-c("TSS","gene","survival","p_survival","score_survival","activation","p_activation","score_activation","i","pi","scorei","a","pa","scorea")
 stopifnot(nrow(sc)==5109,sum(sc$gene=="NTC")==2555)
 keep0(sc[,c("TSS","gene","survival","p_survival","i","pi","scorei","a","pa","scorea")],"Screen")
}


# ----- 07  check -----

# Optional source reconstruction. Offline results never depend on network access.
rawcheck<-function(){
 mode<-Sys.getenv("AD9_505_MODE","offline")
 sunpath<-Sys.getenv("AD9_505_SUN","")
 stopifnot(mode%in%c("offline","download","external","full"))
 if(mode=="offline"&&!nzchar(sunpath))return(invisible(NULL))
 dir0<-Sys.getenv("AD9_505_RAW",file.path(proj,"Originals"))
 dir.create(dir0,recursive=TRUE,showWarnings=FALSE)
 mf<-rd("Downloads");nd<-function(k)file.path(dir0,k)
 if(mode!="offline"){
  opts<-oldto<-options(timeout=max(getOption("timeout"),10800));on.exit(options(oldto),add=TRUE);on.exit(options(opts))
  if(mode=="external")mf<-mf[mf$status=="new_download",]
  for(i in seq_len(nrow(mf))){
   dest<-nd(mf$file[i])
   if(!file.exists(dest)){
    tmp<-paste0(dest,".part");message("Downloading ",mf$file[i])
    for(attempt in 1:4){
     status<-tryCatch(utils::download.file(mf$url[i],tmp,method="libcurl",mode="wb"),error=function(e){message(conditionMessage(e));1L})
     if(status==0 && file.exists(tmp) && (endsWith(dest,".json")||file.size(tmp)==mf$bytes[i]))break
     if(attempt<4)Sys.sleep(2^attempt)
    }
    stopifnot(status==0,file.size(tmp)>0)
    if(!endsWith(dest,".json"))stopifnot(file.size(tmp)==mf$bytes[i],unname(tools::md5sum(tmp))==mf$md5[i])
    stopifnot(file.rename(tmp,dest))
   }
   if(unname(tools::md5sum(dest))!=mf$md5[i]){
    if(endsWith(dest,".json"))warning("Dynamic catalog changed. Checking membership in full mode.")
    else stop("Checksum mismatch: ",mf$file[i]," . Check source version or use offline mode.")
   }
  }
 }
 if(mode=="download"&&!nzchar(sunpath))return(invisible(NULL))
 dir.create(cache,recursive=TRUE,showWarnings=FALSE)
 if(mode%in%c("external","full")){
  for(k in c("readxl","edgeR"))if(!requireNamespace(k,quietly=TRUE))stop("Missing ",k)
  ext_input(dir0)
 }
 if(mode=="full"){
  for(k in c("Matrix","hdf5r","jsonlite"))if(!requireNamespace(k,quietly=TRUE))stop("Missing ",k)
  ice(nd("ice.h5ad"),nd("84ce6.json"))
 }
 if(nzchar(sunpath)){
  v<-list.files(sunpath,recursive=TRUE,full.names=TRUE)
  exact<-function(n){j<-which(basename(v)==n);stopifnot(length(j)==1);v[j]}
  sun_raw(exact("PFC_raw_5ef72c790751_281a4b7ad6c2.rds"),exact("PFC_donor_counts.csv"),exact("PFC_state_library_keys.csv"))
 }
 f<-list.files(cache,pattern="[.]csv$")
 valid<-vapply(f,function(k){
  rf<-function(w)read.csv(file.path(w,k),check.names=FALSE,na.strings=c("","NA"))
  isTRUE(all.equal(rf(I),rf(cache),tolerance=1e-6))
 },logical(1))
 put(data.frame(file=f,match=valid),"Derived_check",audit)
 writeLines(capture.output(sessionInfo()),file.path(audit,"Upstream_session.txt"))
 if(!length(f)||!all(valid))stop("Raw verification failed. Check Derived_check.csv.")
}
rawcheck()


# ----- 08  fit -----

# ----- Robust inference. HC3 for independent people. CR1 by donor for repeated regions.
fit1<-function(y,Z,w,id=NULL){
 q<-qr(Z);X<-cbind(Z[,q$pivot[seq_len(q$rank)],drop=FALSE],contrast=w)
 n<-nrow(X);k<-ncol(X);fit<-lm.fit(X,y);stopifnot(k==fit$rank,!anyNA(fit$coefficients))
 inv<-solve(crossprod(X));e<-fit$residuals
 if(is.null(id)){
  h<-rowSums((X%*%inv)*X);stopifnot(max(h)<.9999999)
  u<-X*as.numeric(e/(1-h));V<-inv%*%crossprod(u)%*%inv;df<-n-k;m<-n
 }else{
  m<-un(id);u<-rowsum(X*e,id)
  V<-inv%*%crossprod(u)%*%inv*(m/(m-1))*((n-1)/(n-k));df<-m-1
 }
 b<-as.numeric(fit$coefficients[k]);s<-sqrt(V[k,k]);h<-qt(.975,df)*s
 data.frame(n=m,rows=n,df=df,beta=b,se=s,lo=b-h,hi=b+h,p=2*stats::pt(-abs(b/s),df))
}
fdr<-function(t){t$q<-p.adjust(t$p,"BH");t}


# ----- 09  human -----

RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(50504)
atlas<-rd("Atlas")
rownorm<-function(tot,L)as.data.frame(sweep(as.matrix(tot[,genes,drop=FALSE]),1,L,"/")*1e6)
states<-function(b)if(b=="Sun")paste0("MG",c(0:8,10:12))else c("Homeo","Adapt","ADAM","Prolif","exAM")
make<-function(b,part=0,st="all",minn=20){
 d<-rd(b);if(b!="Sun")d$dx<-as.numeric(d$dx)
 t<-if(b=="Sun")rd("Sun_state")else atlas
 t<-t[t$donor%in%d$donor,];if(part>0)t<-t[t$half==part,]
 if(st!="all")t<-t[t$state==st,]
 u<-as.data.frame(rowsum(as.matrix(t[c("n","lib",genes)]),t$donor))
 d<-d[d$donor%in%rownames(u)[u$n>=minn],];d<-d[order(d$donor,method="radix"),]
 if(!nrow(d))return(list(d=d))
 u<-u[d$donor,];stopifnot(identical(rownames(u),d$donor))
 if(st=="all"&&!part){
  stopifnot(same(d$n,u$n),same(d$lib,u$lib))
  for(g in c("AFMID","HAAO","NAMPT"))stopifnot(same(u[[g]],d[[paste0("count_",g)]]))
 }else d$tmm<-1
 d$n<-u$n;d$lib<-u$lib;d$depth<-log2(d$lib/d$n);d$yield<-log2(d$n);d$co<-b
 T<-matrix(0,nrow(d),length(states(b)),dimnames=list(d$donor,states(b)))
 v<-t[t$donor%in%d$donor,]
 for(k in unique(v$state)){
  tt<-v[v$state==k,];ii<-rowsum(tt$n,tt$donor)
  T[rownames(ii),k]<-ii[,1]
 }
 P<-T/d$n;stopifnot(all(abs(rowSums(P)-1)<1e-9))
 list(d=d,x=rownorm(u,d$lib*d$tmm),P=P,u=u)
}
design<-function(a,mix=TRUE,dx=TRUE,tech=TRUE){
 d<-a$d;b<-d$co[1];X<-cbind(c0=1,age=d$age,male=d$male)
 if(tech)X<-cbind(X,depth=d$depth,yield=d$yield)
 if(b=="Sun")X<-cbind(X,pmi=d$pmi,batches=d$batches)
 if(dx){
  if(b=="Sun")X<-cbind(X,early=1*(d$dx=="earlyAD"),late=1*(d$dx=="lateAD"))
  else X<-cbind(X,dx=d$dx)
 }
 if(mix)X<-cbind(X,a$P)
 stopifnot(all(is.finite(X)));X
}
covg<-function(a){
 d<-a$d;L<-d$lib*d$tmm;m<-min(table(d$dx))
 req<-ceiling(if(m>10)10+.7*(m-10)-1e-10 else m)
 many(names(panel),function(k)many(panel[[k]],function(g){
  y<-a$u[[g]];r<-sum(y/L>=10/median(L))
  data.frame(cohort=d$co[1],module=k,gene=g,n=length(y),positive=sum(y>0),detect=mean(y>0),total=sum(y),median=median(a$x[[g]]),above=r,need=req,pass=r>=req&&sum(y)>=15)
 }))
}
score<-function(v,kset=panel$Kyn){
 dens<-function(g)all(is.finite(v[[g]]))&&sd(v[[g]])>0
 pool<-function(g){
  g<-g[vapply(g,dens,logical(1))]
  if(!length(g))return(rep(NA_real_,nrow(v)))
  z(rowMeans(vapply(g,function(j)zr(v[[j]]),numeric(nrow(v)))))
 }
 a<-as.data.frame(setNames(lapply(mods[-1],function(j)pool(panel[[j]])),mods[-1]))
 a$K<-pool(kset);a$S<-pool("NAMPT")
 a$B<-z(a$S-a$K);a$J<-z(a$S+a$K);a
}
balance_names<-c("B","K","S","J")
collect<-function(index,f)many(index,function(i)cbind(data.frame(id=i),f(i)))
A<-setNames(lapply(banks,function(b){a<-make(b);a$s<-score(a$x);a}),banks)
qual<-many(A,covg)
put(qual,"01_Coverage")
Q<-many(A,function(a){
 b<-a$d$co[1];g<-qual[qual$cohort==b,];ok<-sum(g$pass[g$module=="Kyn"])
 r<-cor(a$s$S,a$s$K);m<-a$x[panel$Kyn];R<-cor(m,method="spearman")
 data.frame(cohort=b,n=nrow(m),nuclei=sum(a$d$n),passed_K=ok,pass_S=g$pass[g$gene=="NAMPT"],usable=ok>=3&&g$pass[g$gene=="NAMPT"],
   mean_pair_r=mean(R[upper.tri(R)]),min_pair_r=min(R[upper.tri(R)]),max_pair_r=max(R[upper.tri(R)]),
   alpha=5*mean(R[upper.tri(R)])/(1+4*mean(R[upper.tri(R)])),r_KS=r,
   r_KS_adj=cor(qr.resid(qr(design(a)),as.matrix(a$s[c("K","S")])))[1,2])
})
put(Q,"02_Human_summary");print(Q)
put(many(A,function(a)cbind(a$d[c("co","donor","dx","age","male","n","lib","tmm")],a$s)),"03_Scores")
coefs<-function(a,target,s=a$s,X=design(a),var="B",cov="J"){
 fit1(s[[target]],cbind(X,as.matrix(s[cov])),s[[var]])
}
main<-fdr(many(banks,function(b)many(targets,function(y){
 a<-A[[b]];s<-a$s;f<-coefs(a,y)
 X<-cbind(design(a),s$J);r<-cor(qr.resid(qr(X),as.matrix(s[c("B",y)])))[1,2]
 cbind(data.frame(cohort=b,target=y,partial_r=r),f)
})))
put(main,"04_Function_primary");print(main[,c("cohort","target","beta","lo","hi","p","q")])
separate<-fdr(many(banks,function(b)many(targets,function(y)many(c("K","S","J"),function(v){
 a<-A[[b]];f<-coefs(a,y,var=v,cov=switch(v,K="S",S="K",J="B"))
 cbind(data.frame(cohort=b,target=y,term=v),f)
}))))
put(separate,"05_Components")
joint<-fdr(many(banks,function(b)many(targets,function(y)many(c(panel$Kyn,"NAMPT","NAPRT","NMNAT1","NMNAT2","NMNAT3","NADSYN1"),function(g){
 a<-A[[b]];f<-fit1(a$s[[y]],design(a),zr(a$x[[g]]))
 cbind(data.frame(cohort=b,target=y,gene=g,pass=qual$pass[qual$cohort==b&qual$gene==g]),f)
}))))
put(joint,"06_Individual_genes")
coherence<-many(banks,function(b){
 a<-A[[b]];M<-sapply(a$x[c(panel$Kyn,"NAMPT")],zr)
 R<-cor(qr.resid(qr(design(a)),M));ix<-which(upper.tri(R),arr.ind=TRUE)
 data.frame(cohort=b,g1=colnames(R)[ix[,1]],g2=colnames(R)[ix[,2]],rho=R[ix])
})
put(coherence,"07_Gene_structure")
dxlist<-c("Sun","MSSM")
dxmod<-function(b,y,interact=FALSE,mix=TRUE){
 a<-A[[b]];s<-a$s;d<-a$d
 X<-design(a,mix,dx=FALSE);w<-d$dx
 if(b=="Sun"){
  w<-as.integer(d$dx=="lateAD");e<-as.integer(d$dx=="earlyAD");X<-cbind(X,e)
  if(interact)X<-cbind(X,e*s$B,e*s$J)
 }
 if(interact){X<-cbind(X,w,s$B,s$J,w*s$J);w<-w*s$B}
 cbind(data.frame(cohort=b,term=y,mix=mix),fit1(s[[y]],X,w))
}
diag0<-many(c(TRUE,FALSE),function(m)fdr(many(dxlist,function(b)many(balance_names,function(y)dxmod(b,y,FALSE,m)))))
put(diag0,"08_Diagnosis")
dxfunc<-fdr(many(dxlist,function(b)many(targets,function(y)dxmod(b,y,TRUE))))
put(dxfunc,"09_AD_interaction")



# ----- 10  sea -----

# Independent pathology context. Use a common eligible library set for all six genes.
getsea<-function(){
 v<-subset(rd("S_factors"),scope=="SEA"&min_n==20)
 t<-rd("S_libraries");d<-t[match(v$id,t$id),];d$tmm<-v$tmm;d<-d[d$state=="All",]
 gg<-c(panel$Kyn,"NAMPT")
 e<-subset(rd("04_Expression_by_state"),scope=="SEA"&state=="All"&min_n==20&n>=10&pass&gene%in%gg)
 tab<-table(paste(e$region,e$assay));d$cell<-paste(d$region,d$assay)
 d<-d[d$cell%in%names(tab)[tab==6],]
 stopifnot(!anyDuplicated(d[c("donor","region","assay")]))
 addr<-function(x)paste(x$donor,x$region,x$assay)
 for(k in c("MG0","MG2")){
  ss<-t[t$state==k,];i<-match(addr(d),addr(ss));d[[k]]<-ifelse(is.na(i),0,ss$n[i])/d$n
 }
 for(k in gg)d[[k]]<-d[[paste0("umi_",k)]]*1e6/(d$lib*d$tmm)
 d$depth<-log2(d$lib/d$n);d$yield<-log2(d$n)
 u<-rd("SEA_path");i<-match(paste(d$donor,d$region),paste(u$donor,u$region))
 stopifnot(!anyNA(i))
 ex<-c(gg,"depth","yield","MG0","MG2")
 a<-cbind(d[c("donor","region","assay","n",ex)],u[i,c("age","male","pmi","CERAD","Braak","APOE4","CPS_Ab","CPS_Tau","A6E10","AT8")])
 put(a,"10_SEA_libraries")
 for(k in ex)d[[k]]<-ave(d[[k]],d$cell,FUN=function(x)(rank(x)-.5)/length(x))
 c1<-aggregate(d[ex],d[c("donor","region")],mean)
 c2<-aggregate(c1[ex],c1["donor"],mean)
 b<-cbind(c2,a[match(c2$donor,a$donor),c("age","male","pmi","CERAD","Braak","APOE4","CPS_Ab","CPS_Tau")])
 b$regions<-as.numeric(table(factor(c1$donor,levels=b$donor)))
 b$K<-z(rowMeans(sapply(b[panel$Kyn],zr)));b$S<-zr(b$NAMPT)
 b$B<-z(b$S-b$K);b$J<-z(b$S+b$K)
 message("SEA: ",nrow(a)," records, ",nrow(c1)," combinations, ",nrow(b)," donors")
 b
}
sea<-getsea();put(sea,"11_SEA_donors")
pathmod<-many(c("primary","noMix","APOE","CPS"),function(type){
 terms<-if(type=="CPS")c("CPS_Ab","CPS_Tau")else c("CERAD","Braak")
 X<-model.matrix(~age+male+pmi+depth+yield,sea)
 if(type!="noMix")X<-cbind(X,sea$MG0,sea$MG2)
 if(type=="APOE")X<-cbind(X,sea$APOE4)
 fdr(many(terms,function(k)many(balance_names,function(g){
  w<-sea[[k]];if(type=="CPS")w<-zr(w)
  cbind(data.frame(model=type,endpoint=k,term=g),fit1(sea[[g]],X,w))
 })))
})
put(pathmod,"12_SEA_pathology")
print(pathmod[1:8,c("endpoint","term","beta","p","q")])



# ----- 11  robust -----

# Stability estimates retain the same endpoints. No selection by sign.
common<-Reduce(intersect,lapply(banks,function(b)with(qual,gene[pass&cohort==b&module=="Kyn"])))
sens<-many(banks,function(b){
 many(c("main","noMix","MIN50","MIN100","common","noJ","background",paste0("omit_",panel$Kyn)),function(test){
 a<-A[[b]]
 if(startsWith(test,"MIN"))a<-make(b,minn=as.integer(sub("MIN","",test)))
 use<-if(test=="common")common else setdiff(panel$Kyn,sub("omit_","",test))
 s<-score(a$x,use);X<-design(a,mix=test!="noMix")
 if(test=="background")X<-cbind(X,s$Background,s$Traffic)
 if(test!="noJ")X<-cbind(X,s$J)
 many(targets,function(y)cbind(data.frame(cohort=b,test=test,target=y),fit1(s[[y]],X,s$B)))
 })
})
put(sens,"13_Sensitivity")
# Nonoverlapping nuclei. One fixed balanced division per donor. Estimates are not independent replications.
split0<-many(c("HBCC","MSSM"),function(b){
 a<-make(b,1);a2<-make(b,2);keys<-intersect(a$d$donor,a2$d$donor)
 suba<-function(d){
  i<-match(keys,d$d$donor);d$d<-d$d[i,];d$x<-d$x[i,];d$P<-d$P[i,,drop=FALSE]
  d$s<-score(d$x);d
 }
 q<-list(suba(a),suba(a2))
 X<-cbind(design(q[[1]]),q[[2]]$d$depth,q[[2]]$d$yield,q[[2]]$P)
 many(1:2,function(i)many(targets,function(y){
 s<-q[[i]]$s;t<-q[[3-i]]$s
 many(c("B","K","S"),function(k){
  other<-switch(k,B="J",K="S",S="K")
  cbind(data.frame(cohort=b,order=if(i==1)"A_B"else"B_A",target=y,term=k),fit1(t[[y]],cbind(X,s[[other]]),s[[k]]))
 })
 }))
})
put(split0,"14_Split_nuclei")
# Direct states. Keep the same quantitative abundance rule within states.
stgate<-list();stcalc<-list()
for(b in banks)for(st in states(b)){
 a<-make(b,st=st);n<-nrow(a$d)
 m<-if(n)min(table(factor(a$d$dx,levels=unique(A[[b]]$d$dx))))else 0
 key<-paste(b,st)
 pk<-ps<-NA_integer_
 if(n>=10&&m>0){cv<-covg(a);pk<-sum(cv$pass[cv$module=="Kyn"]);ps<-as.integer(cv$pass[cv$gene=="NAMPT"])}
 ok<-n>=50&&m>=10&&pk>=3&&ps==1
 stgate[[key]]<-data.frame(cohort=b,state=st,n=n,min_group=m,n_K=pk,pass_S=ps,eligible=ok)
 if(ok){
  s<-score(a$x);X<-design(a,FALSE)
  stcalc[[key]]<-many(targets,function(y)cbind(data.frame(cohort=b,state=st,target=y),fit1(s[[y]],cbind(X,s$J),s$B)))
 }
}
put(join(stgate),"15_State_gate")
statesfit<-fdr(join(stcalc));put(statesfit,"16_Within_state")
# Matched backgrounds. Preserve each feature's expression and detection neighborhood.
# Draw one distinct control per feature for 2000 panels. Store coefficients and empirical tails.
set.seed(50522)
Nnull<-2000L
nullrun<-lapply(banks,function(b){
 a<-A[[b]];d<-a$d
 m<-rd(paste0(b,"_match"));u<-rd(paste0(b,"_control"));stopifnot(identical(d$donor,u$donor))
 g<-c(panel$Kyn,"NAMPT")
 sr<-sapply(as.data.frame(u[-1])/(d$lib*d$tmm),zr)
 sets<-lapply(g,function(k)match(m$feature[m$target==k],colnames(sr)))
 draw<-function(){
  repeat{
   j<-vapply(sets,function(k)k[sample.int(length(k),1)],integer(1))
   if(!anyDuplicated(j))return(j)
  }
 }
 ix<-replicate(Nnull,draw())
 X<-qr(design(a));Y<-qr.resid(X,as.matrix(a$s[targets]))
 calc<-function(k,s){
  B<-z(s-k);J<-z(s+k);r<-qr.resid(X,cbind(B,J))
  u<-r[,1]-r[,2]*sum(r[,1]*r[,2])/sum(r[,2]^2)
  as.numeric(crossprod(u,Y)/sum(u^2))
 }
 many(c("both","hold_NAMPT"),function(type){
  sim<-vapply(seq_len(Nnull),function(i){
   j<-ix[,i];k<-z(rowMeans(sr[,j[1:5]]))
   s<-if(type=="both")sr[,j[6]]else a$s$S
   calc(k,s)
  },numeric(3))
  many(1:3,function(k)data.frame(cohort=b,mode=type,target=targets[k],iteration=seq_len(Nnull),beta=sim[k,]))
 })
})
nul<-join(nullrun)
put(nul,"17_Matched_draws")
nullsum<-many(banks,function(b)many(c("both","hold_NAMPT"),function(t)many(targets,function(y){
 v<-nul$beta[nul$cohort==b&nul$mode==t&nul$target==y];obs<-main$beta[main$cohort==b&main$target==y]
 lo<-sum(v<=obs);up<-sum(v>=obs)
 data.frame(cohort=b,target=y,mode=t,observed=obs,median=median(v),lo=quantile(v,.025),hi=quantile(v,.975),percentile=mean(v<=obs),tail=min(1,2*(1+min(lo,up))/(length(v)+1)))
})))
put(nullsum,"18_Matched_summary")
# Additional diagnostic after reviewing K and S separately. The five K genes are entered jointly with S.
conditional<-fdr(many(banks,function(b)many(targets,function(y){
 a<-A[[b]];M<-as.data.frame(sapply(a$x[c(panel$Kyn,"NAMPT")],zr))
 many(names(M),function(g)cbind(data.frame(cohort=b,target=y,gene=g),fit1(a$s[[y]],cbind(design(a),as.matrix(M[setdiff(names(M),g)])),M[[g]])))
})))
put(conditional,"19_Conditional_genes")
# Partial plots. All residuals keep the original SD scaling.
dots<-many(banks,function(b){
 a<-A[[b]];s<-a$s;e<-qr.resid(qr(cbind(design(a),s$J)),as.matrix(s[c("B",targets)]))
 data.frame(cohort=b,donor=a$d$donor,e)
})
put(dots,"20_Plot_residuals")



# ----- 12  models_ext -----

# Analyze standardized expression contrasts only. Do not infer animals or undocumented pairings.
ext<-rd("GEO")
uptake<-c("GSE205803","GSE165306","GSE229418","GSE113539")
sts<-unique(ext$study)
extqual<-many(sts,function(k){
 a<-ext[ext$study==k,]
 many(genes,function(g){
  u<-a[[g]];ok<-all(is.finite(u))&&sd(u)>0
  data.frame(study=k,gene=g,n=nrow(a),unit=a$unit[1],measured=sum(is.finite(u)),unique=un(u[is.finite(u)]),usable=ok)
 })
})
put(extqual,"21_GEO_coverage")
scx<-many(sts,function(k){
 a<-ext[ext$study==k,];keep<-extqual$gene[extqual$study==k&extqual$usable]
 s<-score(a)
 kk<-intersect(keep,panel$Kyn)
 if(length(kk)<4)s[c("K","B","J")]<-NA_real_
 for(j in targets)if(length(intersect(keep,panel[[j]]))<.7*length(panel[[j]]))s[[j]]<-NA_real_
 for(j in c(panel$Kyn,"NAMPT","NAPRT","NADSYN1","NMNAT1","NMNAT2","NMNAT3"))s[[j]]<-if(j%in%keep)zr(a[[j]])else NA_real_
 cbind(a[c("study","sample","diagnosis","stratum","sex","run")],K_n=length(kk),K_genes=paste(kk,collapse="|"),s)
})
names(scx)[3]<-"contrast_x"
put(scx,"22_GEO_scores")
geo_terms<-c("K","S","B","J",targets,panel$Kyn,"NAPRT","NMNAT1","NMNAT2","NMNAT3","NADSYN1")
extfit<-many(sts,function(k){
 a<-scx[scx$study==k,];w<-a$contrast_x
 X<-if(k=="GSE165306")model.matrix(~stratum+sex+factor(run),a)else if(un(a$stratum)>1)model.matrix(~stratum,a)else matrix(1,nrow(a),1)
 many(geo_terms,function(g){
  y<-a[[g]]
  if(!all(is.finite(y)))return(NULL)
  cbind(data.frame(study=k,term=g,n_lower=sum(w==0),n_higher=sum(w==1),K_n=a$K_n[1]),fit1(y,X,w))
 })
})
extfit$q_expl<-NA_real_
for(group in list(uptake,setdiff(sts,uptake))){
 i<-extfit$study%in%group
 extfit$q_expl[i]<-p.adjust(extfit$p[i],"BH")
}
put(extfit,"23_GEO_contrasts")
strat<-many(sts,function(k){
 a<-scx[scx$study==k,]
 many(ord(a$stratum),function(h){
  d<-a[a$stratum==h,]
  many(geo_terms,function(g){
   y<-d[[g]];w<-d$contrast_x
   if(!all(is.finite(y)))return(NULL)
   data.frame(study=k,stratum=h,term=g,low=mean(y[w==0]),high=mean(y[w==1]),delta=mean(y[w==1])-mean(y[w==0]))
  })
 })
})
put(strat,"24_GEO_strata")
# If libraries in GSE205803 were paired, every 4-by-4 bijection within age is possible.
# Do not identify any one of them as the biological pairing.
perm4<-as.matrix(expand.grid(rep(list(1:4),4)));perm4<-perm4[apply(perm4,1,un)==4,]
comb<-as.matrix(expand.grid(1:24,1:24))
xx<-scx[scx$study=="GSE205803",]
bounds<-many(c("K","S","B","J",targets,panel$Kyn),function(k){
 mat<-lapply(c("Young","Old"),function(h){
  d<-xx[xx$stratum==h,];y<-d[[k]];Y<-y[d$contrast_x==1];X<-y[d$contrast_x==0]
  t(apply(perm4,1,function(j)Y-X[j]))
 })
 dd<-cbind(mat[[1]][comb[,1],],mat[[2]][comb[,2],])
 s<-apply(dd,1,sd)/sqrt(8)
 stopifnot(max(abs(rowMeans(dd)-mean(dd)))<1e-9)
 data.frame(term=k,arrangements=nrow(dd),mean_delta=mean(dd),min_SE=min(s),max_SE=max(s),min_positive=min(rowSums(dd>0)),max_positive=max(rowSums(dd>0)))
})
put(bounds,"25_Pairing_bounds")
# Human iTF-Microglia. TSS rows remain separate and are never collapsed by choosing the best P.
s0<-rd("Screen")
sc<-many(c("CRISPRi","CRISPRa"),function(k){
 t<-if(k=="CRISPRi")"i"else"a";u<-s0$gene!="NTC";p<-s0[[paste0("p",t)]]
 r<-data.frame(mode=k,site=s0$TSS[u],gene=s0$gene[u],effect=s0[[t]][u],p=p[u],q_screen=p.adjust(p[u],"BH"),score=s0[[paste0("score",t)]][u],survival_KD=s0$survival[u],p_survival_KD=s0$p_survival[u])
 v<-s0[[paste0("score",t)]][!u]
 r$NTC_abs_tail<-vapply(abs(r$score),function(x)(1+sum(abs(v)>=x))/(length(v)+1),numeric(1))
 r
})
sc<-sc[sc$gene%in%genes,];sc$q_panel<-NA_real_
i<-sc$gene%in%c(panel$Kyn,"NAMPT","NAPRT",panel$Downstream)
sc$q_panel[i]<-p.adjust(sc$p[i],"BH")
put(sc,"26_Synaptosome")
put(data.frame(gene=genes,sites=vapply(genes,function(k)sum(s0$gene==k),integer(1))),"27_Screen_coverage")



# ----- 13  extra -----

# Exploratory checks for small group sizes and residual composition bias.
exact<-fdr(many(uptake,function(k){
 d<-scx[scx$study==k,];w<-d$contrast_x
 block<-paste(d$stratum,d$sex,d$run)
 blocks<-lapply(ord(block),function(h)which(block==h))
 ways<-lapply(blocks,function(i){
   m<-sum(w[i]);n<-length(i)
   if(m==0||m==n)return(matrix(w[i],n,1))
   combn(n,m,FUN=function(q)as.numeric(seq_len(n)%in%q))
 })
 choice<-as.matrix(expand.grid(lapply(ways,function(a)seq_len(ncol(a)))))
 W<-matrix(0,length(w),nrow(choice))
 for(i in seq_along(blocks))W[blocks[[i]],]<-ways[[i]][,choice[,i],drop=FALSE]
 wc<-w-ave(w,block);den<-sum(wc^2);stopifnot(den>0)
 many(geo_terms,function(g){
  y<-d[[g]];if(!all(is.finite(y)))return(NULL)
  yd<-y-ave(y,block);obs<-sum(wc*yd)/den;v<-as.numeric(crossprod(W,yd))/den
  data.frame(study=k,term=g,informative=sum(wc!=0),assignments=nrow(choice),beta_strict=obs,p=mean(abs(v)>=abs(obs)-1e-10))
 })
}))
put(exact,"28_Restricted_permutations")
# Actual stratum medians on each source's own scale. Never combine numeric TPM, CPM and logRPKM directly.
scale0<-many(uptake,function(k){
 d<-ext[ext$study==k,]
 many(ord(d$stratum),function(h){
  a<-d[d$stratum==h,]
  many(c(panel$Kyn,"NAMPT"),function(g){
   y<-a[[g]]
   data.frame(study=k,stratum=h,term=g,unit=a$unit[1],n0=sum(a$diagnosis==0),n1=sum(a$diagnosis==1),
     median0=median(y[a$diagnosis==0]),median1=median(y[a$diagnosis==1]))
  })
 })
})
put(scale0,"29_Raw_medians")
# Diagnosis, six separate genes and leave-one-out influence on the joint score.
extra0<-many(dxlist,function(b){
 a<-A[[b]];X<-design(a,dx=FALSE);w<-a$d$dx
 if(b=="Sun"){X<-cbind(X,as.integer(w=="earlyAD"));w<-as.integer(w=="lateAD")}
 many(c(panel$Kyn,"NAMPT"),function(g){
  d<-score(a$x,setdiff(panel$Kyn,g))
  val<-if(g=="NAMPT")d$K else d$J
  f<-fit1(zr(a$x[[g]]),X,w);h<-fit1(val,X,w)
  cbind(data.frame(cohort=b,gene=g),f,remaining_beta=h$beta)
 })
})
put(fdr(extra0),"30_Dx_individual")
# Contribution of the two transformed axes to the coefficient.
iden<-many(banks,function(b)many(targets,function(y){
 s<-A[[b]]$s;u<-separate[separate$target==y&separate$cohort==b,]
 obs<-main$beta[main$target==y&main$cohort==b]
 check<-sd(s$S-s$K)*(u$beta[u$term=="S"]-u$beta[u$term=="K"])/2
 stopifnot(abs(obs-check)<1e-9)
 data.frame(cohort=b,target=y,beta_B=obs,from_components=check,abs_error=abs(check-obs))
}))
put(iden,"31_Algebra_check")



# ----- 14  rate -----

# Exploratory count-scale check after gene-level findings. Same 12 comparisons as table 30.
rate<-fdr(many(dxlist,function(b){
 a<-A[[b]];d<-a$d;Z<-design(a,dx=FALSE);w<-d$dx
 if(b=="Sun"){Z<-cbind(Z,early=as.numeric(w=="earlyAD"));w<-as.numeric(w=="lateAD")}
 q<-qr(Z);X<-cbind(Z[,q$pivot[seq_len(q$rank)],drop=FALSE],case=w)
 many(c(panel$Kyn,"NAMPT"),function(g){
  y<-a$u[[g]];k<-ncol(X);df<-length(y)-k
  m<-glm.fit(X,y,family=poisson(),offset=log(d$lib*d$tmm))
  stopifnot(m$converged,m$rank==k)
  mu<-m$fitted.values;V<-solve(crossprod(X,X*mu))
  h<-rowSums((X%*%V)*X)*mu;stopifnot(max(h)<.99999)
  se<-sqrt((V%*%crossprod(X*as.numeric((y-mu)/(1-h)))%*%V)[k,k])
  beta<-m$coefficients[k];wide<-se*qt(.975,df)
  data.frame(cohort=b,gene=g,rate_ratio=exp(beta),lo=exp(beta-wide),hi=exp(beta+wide),p=2*stats::pt(-abs(beta/se),df))
 })
}))
put(rate,"32_Dx_count_check")



# ----- 15  plots -----


# Vector PDF and print-quality PNG. Charted points come from output tables only.
ink<-"#153044";muted<-"#4A6474";teal<-"#00796E";blue<-"#356594";rust<-"#BB4B2D";purple<-"#745383"
faint<-"#DFE8EB";paper<-"#F4F8F9"
tx<-function(x,y,s,sz=11,col=ink,adj=.5,font=1) grid::grid.text(s,x/100,y/100,just=c(adj,.5),gp=grid::gpar(col=col,fontsize=sz,fontface=font,fontfamily="sans"))
boxg<-function(x,y,w,h,c)grid::grid.rect(x/100,y/100,w/100,h/100,gp=grid::gpar(fill=c,col=NA))
ln<-function(x,y,b=x,t=y,col=faint,lwd=1,lty=1)grid::grid.segments(x/100,y/100,b/100,t/100,gp=grid::gpar(col=col,lwd=lwd,lty=lty,lineend="butt"))
dot<-function(x,y,c,r=1.3,fill=c)grid::grid.circle(x/100,y/100,r=grid::unit(r,"mm"),gp=grid::gpar(col=c,fill=fill,lwd=1))
mark<-function(x,y,a,s){tx(x,y,a,18,teal,0,2);tx(x+2.6,y,s,14.7,ink,0,2)}
figOut<-function(dir,nm,fun,W=10.2,H=9.635){
 dir.create(dir,showWarnings=FALSE,recursive=TRUE)
 for(dev in c("pdf","png")){
   where<-file.path(dir,paste0(nm,".",dev))
   if(dev=="pdf"){
     if(capabilities("cairo"))grDevices::cairo_pdf(where,W,H) else grDevices::pdf(where,W,H,useDingbats=FALSE)
   }else grDevices::png(where,width=W,height=H,units="in",res=360,type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"))
   tryCatch({grid::grid.newpage();fun()},finally=grDevices::dev.off())
 }
}
fmt<-function(x,k=3)sprintf(paste0("%+.",k,"f"),x)
pp<-function(x)ifelse(is.na(x),"--",ifelse(x<.001,formatC(x,format="e",digits=1),sprintf("%.3f",x)))
xx<-function(a,b,l,h)function(x) a+(x-l)/(h-l)*(b-a)
dive<-function(z,width=.6){
 pal<-grDevices::colorRampPalette(c("#245589","#74ACC9","#E7F0F4","#FCFCFA","#FAE2D8","#DF8C65","#AD3E26"))(201)
 pal[pmax(1,pmin(201,101+round(z/width*100)))]
}
pt<-function(x,y,col,r=.75,pch=16){
 grid::grid.points(x/100,y/100,default.units="npc",pch=pch,size=grid::unit(r*2.55,"mm"),gp=grid::gpar(col=col,fill=col,lwd=1))
}
curve1<-function(x,y,col,w=1.5){
 grid::grid.lines(x/100,y/100,gp=grid::gpar(col=col,lwd=w))
}
# Forest intervals are reserved for the scale on which they were estimated.
faint2<-"#C6D7DA";pale<-"#91B8C7";amber<-"#DBA33F"
lineH<-function(y)ln(1,y,99,y,faint2,1.05)
tile<-function(x,y,w,h,r,limit=.3,dig=2){
 boxg(x,y,w,h,dive(r,limit));tx(x,y,if(round(r,dig)==0)"0.00"else fmt(r,dig),10.6,if(abs(r)>.66*limit)"white"else ink,.5,2)
}
alpha1<-function(x,a=.6)grDevices::adjustcolor(x,alpha.f=a)
codeq<-function(v)ifelse(v<1e-4,formatC(v,format="e",digits=1),sprintf("%.4f",v))
axis1<-function(f,t,b,cuts){
 for(k in cuts){ln(f(k),b,f(k),t,if(k==0)muted else faint,1,if(k==0)2 else 1);tx(f(k),b-1.55,sprintf("%.1f",k),10,muted)}
}


# ----- 16  f1 -----

cobs<-c(Sun=blue,HBCC=teal,MSSM=purple)
brks<-c(panel$Kyn,"NAMPT")
axisY<-function(f,l,r,cuts,lbl=TRUE){
 for(k in cuts){ln(l,f(k),r,f(k),if(k==0)faint2 else faint,1,if(k==0)2 else 1);if(lbl)tx(l-.7,f(k),k,10,muted,1)}
}
sq<-function(x,y,v,lim=.3,w=9,h=4.3,q=1){
 if(!is.finite(v)){boxg(x,y,w,h,paper);tx(x,y,"NA",10,muted);return()}
 boxg(x,y,w,h,dive(v,lim));tx(x,y,paste0(if(abs(v)<.005)"0.00"else fmt(v,2),if(q<.05)"*"else""),10.6,if(abs(v)>.68*lim)"white"else ink,.5,2)
}
fig1<-function(){
 mark(1.0,97.6,"a","Branch genes in human microglia")
 tx(1.2,93.8,"Donors with detectable RNA (%)",11,muted,0)
 tx(36.5,93.8,"Filled = threshold met",10.6,muted)
 for(j in 1:6){
  x<-13+(j-1)*6.25
  tx(x,89.8,brks[j],10.6,if(j==6)rust else teal,.5,4)
  for(i in 1:3){
   b<-banks[i];y<-85.9-(i-1)*5.25
   w<-qual[qual$cohort==b&qual$gene==brks[j],]
   col<-if(j==6)rust else teal
   if(j==1)tx(1.3,y,b,11,ink,0,2)
   dot(x,y,col,2.5+w$detect*2.45,if(w$pass)col else "white")
   tx(x,y,round(w$detect*100),10.2,if(w$pass)"white"else col,.5,2)
  }
 }
 tx(1.25,70.8,"K = five kynurenine genes",10.7,teal,0,2);tx(29.3,70.8,"S = NAMPT",10.7,rust,0,2)
 ln(48.7,69.7,48.7,98.7)
 mark(50.0,97.6,"b","Functional associations")
 tx(50.2,93.8,"Standardized slope for the relative score, B",11,muted,0)
 for(j in 1:3){
  x<-67+(j-1)*12.4
  tx(x,89.8,targets[j],10.75,ink,.5,2)
  for(i in 1:3){
   b<-banks[i];y<-85.9-(i-1)*5.25
   if(j==1)tx(50.2,y,b,11,ink,0,2)
   w<-main[main$target==targets[j]&main$cohort==b,]
   sq(x,y,w$beta,.25,12.05,4.95,w$q)
  }
 }
 tx(50.2,70.8,"B = standardized S minus K contrast",10.4,muted,0)
 tx(98.7,70.8,"* BH q < 0.05",10.4,ink,1,2)
 lineH(68.3)
 mark(1,65.5,"c","Relative NAMPT expression and the lysosomal program")
 tx(98.65,65.4,"One point per donor",11,muted,1)
 grid::grid.text("Lysosome residual",.016,.475,rot=90,gp=grid::gpar(col=ink,fontface=2,fontsize=11))
 for(i in 1:3){
  b<-banks[i];dc<-cobs[i];d<-dots[dots$cohort==b,];x0<-6.7+31.23*(i-1)
  w<-main[main$target=="Lysosome"&main$cohort==b,]
  fx<-xx(x0,x0+28.5,-3.1,3.1);fy<-xx(37.9,57.4,-2.6,2.6)
  tx(x0,61.5,b,12.5,dc,0,2);tx(x0+28.4,61.5,paste("n =",nrow(d)),11,ink,1,2)
  axis1(fx,57.4,37.9,c(-2,0,2));axisY(fy,x0,x0+28.5,c(-2,0,2),i==1)
  pt(fx(d$B),fy(d$Lysosome),alpha1(dc,.39),.62)
  lim<-range(d$B);curve1(fx(lim),fy(w$beta*lim),ink,2.4)
  tx(x0+14.3,33.35,paste0("Slope ",fmt(w$beta),"     q = ",codeq(w$q)),10.8,dc,.5,2)
 }
 tx(52,30.15,"Relative score residual, adjusted for the joint score and covariates",11,ink,.5,2)
 lineH(27.9)
 mark(1,25.25,"d","Separate branch coefficients")
 tx(1.25,21.65,"Lysosome model",10.7,muted,0)
 dot(23.8,21.65,teal,1.15);tx(25.3,21.65,"K",11,teal,0,2);pt(30,21.65,rust,1.4,18);tx(31.4,21.65,"S",11,rust,0,2)
 tx(47.3,21.65,"95% CI",10.3,muted,1)
 fx<-xx(11.5,46.4,-.16,.46)
 axis1(fx,19.5,5.3,c(-.1,0,.1,.2,.3,.4))
 for(i in 1:3){
  y<-17.1-(i-1)*4.77;b<-banks[i];tx(1.2,y,b,10.8,ink,0,2)
  for(j in 1:2){
   q<-separate[separate$cohort==b&separate$target=="Lysosome"&separate$term==c("K","S")[j],]
   cy<-y+c(.84,-.84)[j];cl<-c(teal,rust)[j]
   ln(fx(q$lo),cy,fx(q$hi),cy,cl,2.4);pt(fx(q$beta),cy,cl,1.28,c(16,18)[j])
  }
 }
 tx(28.8,1.15,"Slope per SD, adjusted for the other branch",10.4,muted)
 ln(48.7,1,48.7,26.5)
 mark(50,25.25,"e","Matched gene sets with NAMPT held fixed")
 tx(50.2,21.65,"2,000 reference sets per cohort",10.6,muted,0)
 ln(84.9,21.65,87.2,21.65,rust,3);tx(88.1,21.65,"Observed",10.7,rust,0,2)
 fx<-xx(60.7,98.1,-.18,.48)
 for(k in c(-.1,0,.1,.2,.3,.4)){ln(fx(k),5,fx(k),19.6,faint);tx(fx(k),3.6,sprintf("%.1f",k),10,muted)}
 for(i in 1:3){
  b<-banks[i];y<-15.4-5.1*(i-1)
  tx(50.25,y+1.3,b,10.8,ink,0,2)
  v<-nul$beta[nul$cohort==b&nul$target=="Lysosome"&nul$mode=="hold_NAMPT"]
  r<-density(v,from=-.18,to=.48,n=320);sy<-y+4*r$y/max(r$y)
  grid::grid.polygon(c(fx(r$x[1]),fx(r$x),fx(tail(r$x,1)))/100,c(y,sy,y)/100,gp=grid::gpar(fill=alpha1(cobs[i],.25),col=NA))
  curve1(fx(r$x),sy,cobs[i],1.55)
  v0<-main$beta[main$cohort==b&main$target=="Lysosome"];ln(fx(v0),y,fx(v0),y+4.1,rust,2.5)
 }
 tx(79,1.15,"Slope for B in the lysosome model",10.4,muted)
}
figOut(Figs,"Figure_1_Balance",fig1)


# ----- 17  f2 -----

fig2<-function(){
 mark(1,97.6,"a","Clinical and pathological contrasts")
 tx(1.2,93.8,"Adjusted coefficients for branch and joint scores",10.7,muted,0)
 yy<-c("Kyn (K)","NAMPT (S)","Relative (B)","Joint (J)")
 for(j in 1:4){
  x<-18+(j-1)*9.4
  tx(x,89.9,c("Sun","MSSM","CERAD","Braak")[j],11.2,ink,.5,2)
  for(i in 1:4){
    y<-86.0-(i-1)*4.45;g<-c("K","S","B","J")[i]
    if(j==1)tx(1.2,y,yy[i],10.5,ink,0,2)
    v<-if(j<=2)diag0[diag0$mix&diag0$cohort==dxlist[j]&diag0$term==g,]else pathmod[pathmod$model=="primary"&pathmod$endpoint==c("CERAD","Braak")[j-2]&pathmod$term==g,]
    sq(x,y,v$beta,.27,9.1,4.19,v$q)
  }
 }
 ln(32,69.8,32,91.4,faint2,1.3)
 tx(22.7,69.1,"AD vs reference",10.7,purple,.5,2)
 tx(41.6,69.1,"SEA-AD per grade",10.7,teal,.5,2)
 tx(1.25,65.75,"* BH q < 0.05 within each eight-test family",10.5,muted,0)
 ln(52.3,64.3,52.3,98.8)
 mark(53.7,97.6,"b","Individual genes by diagnosis")
 dot(55.2,93.8,blue,1.2);tx(57,93.8,"Sun",10.9,blue,0,2)
 pt(65.1,93.8,purple,1.45,18);tx(66.6,93.8,"MSSM",10.9,purple,0,2)
 tx(98.7,93.8,"Count ratios with 95% CI",10.4,muted,1)
 fx<-xx(64.6,98.2,.55,1.85)
 for(k in c(.6,1,1.4,1.8)){
  ln(fx(k),67.6,fx(k),91.1,if(k==1)muted else faint,1,if(k==1)2 else 1)
  tx(fx(k),65.85,sprintf("%.1f",k),10.1,muted)
 }
 for(i in 1:6){
  g<-brks[i];y<-89.1-(i-1)*3.88;tx(53.9,y,g,10.65,ink,0,4)
  for(j in 1:2){
   w<-rate[rate$gene==g&rate$cohort==dxlist[j],]
   cy<-y+c(.69,-.69)[j];col<-c(blue,purple)[j]
   ln(fx(w$lo),cy,fx(w$hi),cy,col,1.6)
   pt(fx(w$rate_ratio),cy,col,1.13,c(16,18)[j])
  }
 }
 lineH(63.35)
 mark(1,60.6,"c","HAAO expression in two amyloid-sorting experiments")
 dot(73.2,60.6,blue,1.2);tx(75.0,60.6,"Negative",10.8,blue,0,2);dot(87,60.6,rust,1.2);tx(88.7,60.6,"Positive",10.8,rust,0,2)
 for(i in 1:2){
  st<-uptake[i];a<-ext[ext$study==st,];o<-(i-1)*50.5
  tx(o+1.26,56.95,c("Ex vivo Aβ42 uptake","5xFAD cortical methoxy-X04")[i],12,ink,0,2)
  tx(o+47.85,56.95,st,10.6,muted,1)
  fy<-xx(38.1,54.35,0,c(16.5,43)[i])
  axisY(fy,o+7.3,o+48.1,if(i==1)c(0,4,8,12,16)else c(0,10,20,30,40))
  grid::grid.text(c("TPM","TMM CPM")[i],(o+1.85)/100,.463,rot=90,gp=grid::gpar(col=ink,fontface=2,fontsize=10.6))
  for(j in 1:2){
   h<-if(i==1)c("Young","Old")[j]else c("M4","M6")[j]
   center<-o+17.8+(j-1)*20.2
   for(r in 0:1){
    val<-a$HAAO[a$stratum==h&a$diagnosis==r];cx<-center+(r-.5)*8.5
    cl<-c(blue,rust)[r+1];dx<-rep(c(0,1,-1,2,-2,1.4,-1.4),length.out=length(val))
    pt(cx+dx,fy(sort(val)),alpha1(cl,.86),1.35)
    ln(cx-2.75,fy(median(val)),cx+2.75,fy(median(val)),ink,1.8)
    tx(cx,36.3,paste0("n = ",length(val)),9.8,muted)
   }
   tx(center,33.95,if(i==1)h else paste0(substr(h,2,2)," months"),10.9,ink,.5,2)
  }
  v<-extfit[extfit$study==st&extfit$term=="HAAO",]
  tx(o+25,30.7,paste0("Adjusted slope ",fmt(v$beta),"     BH q = ",codeq(v$q_expl)),11,if(i==1)blue else rust,.5,2)
 }
 ln(50,30,50,58.1)
 lineH(28.25)
 mark(1,25.65,"d","Positive versus negative libraries")
 tx(1.25,22.1,"Standardized contrasts by study",10.5,muted,0)
 for(j in 1:5){
  x<-17.5+8.05*(j-1);g<-c("B","J","HAAO","Lysosome","Response")[j]
  tx(x,18.85,c("B","J","HAAO","Lyso.","Resp.")[j],10.65,ink,.5,2)
  for(i in 1:4){
   y<-15.95-3.6*(i-1)
   if(j==1)tx(1.2,y,uptake[i],10.2,ink,0,2)
   w<-extfit[extfit$study==uptake[i]&extfit$term==g,]
   sq(x,y,if(nrow(w))w$beta else NA_real_,1.9,7.87,3.4,if(nrow(w))w$q_expl else 1)
  }
 }
 tx(1.25,1.55,"* BH q < 0.05 across 58 tests. NA = insufficient coverage.",10.2,muted,0)
 ln(55.2,1,55.2,26.75)
 mark(56.4,25.65,"e","Synaptosome uptake in iTF-Microglia")
 tx(56.5,22.1,"CRISPRi",10.6,blue,0,2);tx(65.8,22.1,"CRISPRa",10.6,rust,0,2)
 tx(98.7,22.1,"Reported phenotype",10.4,muted,1)
 fx<-xx(69,98.2,-.16,.16)
 for(k in c(-.1,0,.1)){
   ln(fx(k),4.3,fx(k),20.3,if(k==0)muted else faint,1,if(k==0)2 else 1)
   tx(fx(k),2.35,sprintf("%.1f",k),10.1,muted)
 }
 for(i in 1:6){
  y<-19.0-2.74*(i-1);k<-c("KYNU","QPRT_P1","QPRT_P2","NMNAT1","NMNAT3","NADSYN1")[i]
  tx(56.55,y,sub("_"," ",k),10.45,ink,0,4)
  v<-sc$effect[sc$site==k];stopifnot(length(v)==2)
  ln(fx(v[1]),y+.49,fx(v[2]),y-.49,faint2,2.2);dot(fx(v),y+c(.49,-.49),c(blue,rust),1.12)
 }
}
figOut(Figs,"Figure_2_Validation",fig2)

    # Portable ZIP writer for DOCX and a complete rerun archive. The R
    # gzfile connection supplies the raw DEFLATE block and CRC of each file.
    # This avoids an external zip executable, Rtools, Office or a network call.
    zip_files <- function(target,sources,member_names) {
       stopifnot(length(sources)==length(member_names),all(file.exists(sources)),
          !anyDuplicated(member_names),all(grepl("^[A-Za-z0-9_./\\[\\]-]+$",member_names,perl=TRUE)),
          !any(grepl("(^/|[.][.]/)",member_names)),sum(file.size(sources))<5e8)
       u16 <- function(q) as.raw(floor(q/c(1,256))%%256)
       u32 <- function(q) as.raw(floor(q/c(1,256,65536,16777216))%%256)
       scratch <- tempfile("deflate-")
       on.exit(unlink(scratch),add=TRUE)
       bytes <- function(p) readBin(p,"raw",as.integer(file.size(p)))
       localfiles <- entries <- vector("list",length(sources))
       pos <- 0
       dt <- as.POSIXlt(Sys.time())
       dosd <- (dt$year-80L)*512+(dt$mon+1L)*32+dt$mday
       dost <- dt$hour*2048+dt$min*32+floor(dt$sec/2)
       for(i in seq_along(sources)) {
          nm <- charToRaw(member_names[i])
          conn <- gzfile(scratch,"wb",compression=6L)
          tryCatch(writeBin(bytes(sources[i]),conn),finally=close(conn))
          g <- bytes(scratch)
          n <- length(g)
          stopifnot(n>=18L,identical(g[1:4],as.raw(c(31,139,8,0))))
          crc <- g[(n-7):(n-4)]
          rawdef <- g[11:(n-8)]
          baseheader <- c(u16(20),u16(0),u16(8),u16(dost),u16(dosd),crc,u32(length(rawdef)),
                          u32(file.size(sources[i])),u16(length(nm)),u16(0))
          localfiles[[i]] <- c(as.raw(c(80,75,3,4)),baseheader,nm,rawdef)
          entries[[i]] <- c(as.raw(c(80,75,1,2)),u16(20),baseheader,u16(0),u16(0),u16(0),
                            u32(0),u32(pos),nm)
          pos <- pos+length(localfiles[[i]])
       }
       cd <- do.call(c,entries)
       end <- c(as.raw(c(80,75,5,6)),u16(0),u16(0),u16(length(entries)),u16(length(entries)),
                u32(length(cd)),u32(pos),u16(0))
       writeBin(c(do.call(c,localfiles),cd,end),target)
       test <- utils::unzip(target,list=TRUE)
       stopifnot(identical(test$Name,member_names),all(test$Length==file.size(sources)))
       invisible(target)
    }

 fresh<-tempfile("ref");dir.create(fresh);on.exit(unlink(fresh,recursive=TRUE),add=TRUE)
 rf<-file.path(I,"Reference.zip");ids<-utils::unzip(rf,list=TRUE)$Name
 stopifnot(length(ids)==32,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
 utils::unzip(rf,exdir=fresh)
 compare<-function(s){
   read1<-function(f)read.csv(f,check.names=FALSE,na.strings=c("","NA"))
   a<-read1(file.path(fresh,s));b<-read1(file.path(O,s))
   isTRUE(all.equal(a,b,tolerance=1e-7))
 }
 tests<-data.frame(file=ids,matches=vapply(ids,compare,logical(1)))
 put(tests,"Reference_comparison",audit)
 writeLines(capture.output(sessionInfo()),file.path(audit,"R_session.txt"))
 if(!all(tests$matches)){
    warning("At least one table differs. New numerical output retained. Frozen report text withheld. Check Audit.")
    return(invisible(out))
 }
 tmpd<-tempfile("word");dir.create(tmpd);on.exit(unlink(tmpd,recursive=TRUE),add=TRUE)
 utils::unzip(file.path(I,"Word.zip"),exdir=tmpd)
 medias<-file.path(tmpd,"word","media");dir.create(medias,showWarnings=FALSE)
 stopifnot(all(file.copy(file.path(Figs,c("Figure_1_Balance.png","Figure_2_Validation.png")),
                     file.path(medias,c("image1.png","image2.png")))))
 mem<-list.files(tmpd,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
 zip_files(file.path(out,"Report","AD9_Stage5_0_5_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_5_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_5_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 32 tables. Results written to ",out)
 invisible(out)
}
  main()
})
