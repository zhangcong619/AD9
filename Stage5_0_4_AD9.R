# AD9  |  R source only  |  A04
# Local input directory: AD9_Stage5_0_4/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_4.zip
# Archive SHA-256: 6b87a3d40dd27bd6c6d9e546aa373ae4ad3adbf97cdf08218abeb248ef69a906
# Original R SHA-256: a22a1fbea69326751700dee71b0978e21c2c2b9227359384dd468f74fc2beca4
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9  | Stage 5.0.4  |  Cell-state composition and AD pathology
# source("E:/AD9/Stage5_0_4_AD9.R", encoding="UTF-8")
# Standard R >= 4.3, with Cairo. Requires no network or R packages by default.
# Optional: set AD9_504_MODE=full for original atlas, SEA pathology and Leng re-aggregation and verification.
# This mode needs Matrix, hdf5r, readxl, jsonlite and edgeR. AD9_504_RAW sets the download cache.
# AD9_504_SUN may point to the extracted Sun v3.1 folder for an optional checkpoint cross-check.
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
 proj<-file.path(root,"AD9_Stage5_0_4")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="bef280c4ae7cd2ceb225505a126df24f")
    stop("Input index differs from the frozen release: ", local_index, call.=FALSE)

 mf<-read.csv(file.path(I,"MD5.csv"))
 stopifnot(all(grepl("^[A-Za-z0-9_]+[.](csv|zip)$",mf$file)),!anyDuplicated(mf$file))
 bad<-which(is.na(match(mf$md5,unname(tools::md5sum(file.path(I,mf$file))))))
 if(length(bad)||!identical(mf$md5,unname(tools::md5sum(file.path(I,mf$file)))))stop("Inputs changed. Use a fresh output root.")
 out<-file.path(proj,"Rebuild",format(Sys.time(),"%Y%m%d_%H%M%S"))
 while(dir.exists(out))out<-paste0(out,"_1")
 for(n in c("Results","Figures","Report","Audit"))dir.create(file.path(out,n),recursive=TRUE)
 O<-file.path(out,"Results");Figs<-file.path(out,"Figures");audit<-file.path(out,"Audit")


# ----- 01  base -----

pair<-c("AFMID","HAAO");genes<-c(pair,"NAMPT")
ids<-c("ENSG00000183077","ENSG00000162882","ENSG00000105835")
rd<-function(n)read.csv(file.path(I,paste0(n,".csv")),check.names=FALSE,stringsAsFactors=FALSE)
put<-function(a,n,dest=O)write.csv(a,file.path(dest,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
keep0<-function(a,n)put(a,n,cache)
join<-function(a){v<-do.call(rbind,unname(a));rownames(v)<-NULL;v}
many<-function(x,f)join(lapply(x,f))
ord<-function(x)sort(unique(x),method="radix")
un<-function(x)length(unique(x))
kk<-function(a)paste(a$donor,a$region,a$assay,sep="@")
same<-function(a,b,tol=1e-8)isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=tol))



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


# ----- 03  raw1 -----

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
 sel<-sort(c(matchM,hh));ix<-match(ids,readV(h,"raw/var/_index"))
 ng<-length(readV(h,"raw/var/_index"));stopifnot(all(readV(h,"raw/var/feature_name")[ix]==genes))
 reader<-blk(h[["raw/X"]],ng)
 label<-paste(code[sel],state[sel],sep="@")
 keys<-ord(label);keys0<-ord(code[sel])
 info<-data.frame(donor=code[sel][match(keys,label)],state=state[sel][match(keys,label)],n=tabulate(match(label,keys),nbins=length(keys)))
 # Aggregate target genes and all-gene library sizes by state. Recalculate TMM over all genes for MSSM.
 tab<-matrix(0,nrow(info),4);colnames(tab)<-c("lib",genes)
 Y<-Matrix::sparseMatrix(i=integer(),j=integer(),x=numeric(),dims=c(ng,length(keys0)))
 for(a in seq(1,length(id),by=2400)){
   end<-min(length(id),a+2399);q<-which(sel>=a&sel<=end);if(!length(q))next
   x<-reader(a,end)[,sel[q]-a+1,drop=FALSE]
   part<-cbind(Matrix::colSums(x),as.matrix(Matrix::t(x[ix,,drop=FALSE])))
   jj<-match(label[q],keys);u<-unique(jj);tab[u,]<-tab[u,,drop=FALSE]+rowsum(part,jj,reorder=FALSE)
   Y<-Y+x%*%Matrix::sparseMatrix(i=seq_along(q),j=match(code[sel[q]],keys0),x=1,dims=c(length(q),length(keys0)))
   if(a%%24000==1)message("Nuclei processed through ",end)
 }
 t<-cbind(info,tab);stopifnot(all(t$lib>0),sum(t$n)==length(sel))
 keep0(t,"Atlas_state")
 tot<-rowsum(t[,c("n","lib",genes)],t$donor,reorder=FALSE);tot<-tot[keys0,]
 stopifnot(same(tot[,"lib"],Matrix::colSums(Y)))
 mm<-which(startsWith(keys0,"P")&tot[,"n"]>=20)
 mf<-data.frame(donor=keys0[mm],tmm=as.numeric(referenceTMM(Y,mm)))
 keep0(mf,"MSSM_native_TMM")
}
sun_raw<-function(cp,dc,lk){
 d<-read.csv(dc);m<-read.csv(lk);y<-readRDS(cp)$state_counts
 ii<-match(colnames(y),m$key);m<-m[ii,];i<-match(m$subject_id,d$subject_id)
 stopifnot(!anyNA(i),all(m$key==colnames(y)),!anyDuplicated(m$key))
 a<-data.frame(donor=sprintf("U%03d",i),state=m$state,n=m$nuclei,lib=colSums(y),t(y[genes,]))
 keep0(a,"Sun_state")
}


# ----- 04  raw2 -----

path_data<-function(dir){
 getbook<-function(x,sheet=1)as.data.frame(readxl::read_excel(file.path(dir,x),sheet=sheet,guess_max=5000))
 d<-getbook("sea-ad_cohort_donor_metadata_072524.xlsx")
 q<-getbook("sea-ad-quantitative-neuropathology-063026.xlsx",2)
 q<-q[q[["analysis region"]]=="Grey matter",];cp<-getbook("sea-ad_global_and_local_cps_050126.xlsx",2)
 sm<-rd("SEA_metadata")
 u<-ord(d[[1]]);stopifnot(length(u)==84,nrow(d)==84,!anyDuplicated(sm[c("donor","region")]))
 o<-u[as.integer(sub("^S","",sm$donor))]
 k<-match(o,d[[1]]);key0<-paste(o,sm$region)
 qq<-paste(q[[1]],q[[2]]);cc<-paste(cp[[1]],cp[[2]])
 stopifnot(!anyDuplicated(qq),!anyDuplicated(cc))
 a<-match(key0,qq);b<-match(key0,cc);j<-match(o,cp[[1]])
 stopifnot(same(sm$age,d[["Age at Death"]][k]),identical(sm$sex,tolower(d[["Sex"]][k])),
   same(sm$pmi,d$PMI[k]),same(sm$ab_pct,q[["percent 6e10 positive area"]][a]),same(sm$tau_pct,q[["percent AT8 positive area"]][a]))
 ps<-data.frame(donor=sm$donor,region=sm$region,age=sm$age,male=as.numeric(sm$sex=="male"),pmi=sm$pmi,
   CERAD=match(d[["CERAD score"]][k],c("Absent","Sparse","Moderate","Frequent"))-1,
   Braak=match(d$Braak[k],paste("Braak",c("0","I","II","III","IV","V","VI")))-1,
   APOE4=as.integer(grepl("4",d[["APOE Genotype"]][k])),ADNC=d[["Overall AD neuropathological Change"]][k],
   A6E10=q[["percent 6e10 positive area"]][a],AT8=q[["percent AT8 positive area"]][a],
   CPS=cp$CPS_Global[j],CPS_Ab=cp$CPS_Global_ABeta[j],CPS_Tau=cp$CPS_Global_pTau[j],
   local_Ab=cp$CPS_Local_ABeta[b],local_Tau=cp$CPS_Local_pTau[b])
 stopifnot(!anyNA(ps[,c("CERAD","Braak","CPS","CPS_Ab","CPS_Tau")]),!anyNA(d[["APOE Genotype"]]))
 keep0(ps,"SEA_path")
}
leng<-function(dir){
 one<-function(region){
  h<-hdf5r::H5File$new(file.path(dir,paste0(region,".h5ad")),"r");on.exit(h$close_all())
  donor<-readV(h,"obs/donor_id");u<-sort(as.integer(unique(donor)))
  stage<-as.integer(readV(h,"obs/BraakStage"))
  stopifnot(all(readV(h,"obs/sex")=="male"),all(readV(h,"obs/cell_type")=="mature microglial cell"),
       all(stage==stage[match(donor,donor)]),length(u)==10)
  ix<-match(ids,readV(h,"var/_index"));stopifnot(all(readV(h,"var/feature_name")[ix]==genes))
  Y<-blk(h[["X"]],length(readV(h,"var/_index")))(1,length(donor))
  a<-match(as.integer(donor),u)
  v<-Y%*%Matrix::sparseMatrix(i=seq_along(a),j=a,x=1,dims=c(length(a),length(u)))
  z<-as.data.frame(as.matrix(Matrix::t(v[ix,])));names(z)<-paste0("count_",genes)
  data.frame(donor=sprintf("L%02d",u),region=region,Braak=stage[match(u,donor)],n=tabulate(a),lib=as.numeric(Matrix::colSums(v)),
   tmm=as.numeric(edgeR::calcNormFactors(as.matrix(v))),z)
 }
 ans<-many(c("EC","SFG"),one)
 stopifnot(nrow(unique(ans[c("donor","Braak")]))==10,all(ans$n>=20))
 keep0(ans,"Leng")
}


# ----- 05  raw3 -----

# Public myeloid atlas. Keep the donor-level clinical restrictions of the original MSSM analysis.
homeo_check<-function(path,catalog){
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
 sel<-sort(c(matchM,hh));ix<-match(ids,readV(h,"raw/var/_index"))
 ng<-length(readV(h,"raw/var/_index"));stopifnot(all(readV(h,"raw/var/feature_name")[ix]==genes))
 reader<-blk(h[["raw/X"]],ng)
 # Secondary Homeo analysis. Both halves have disjoint nuclei. Split at donor level, not per subtype.
 sel<-sel[state[sel]=="Homeo"];keys0<-ord(code[sel]);di<-match(code[sel],keys0)
 set.seed(50499)
 half<-ave(di,di,FUN=function(x)sample(rep(1:2,length.out=length(x)),size=length(x)))
 subtype<-obs("subtype")[sel]
 stopifnot(all(subtype%in%c("Homeo_PICALM","Homeo_CECR2")))
 key<-paste(code[sel],half,subtype,sep="@");keys<-ord(key);ix0<-match(keys,key)
 info<-data.frame(donor=code[sel][ix0],half=half[ix0],subtype=subtype[ix0],n=tabulate(match(key,keys),nbins=length(keys)))
 tab<-matrix(0,nrow(info),4);colnames(tab)<-c("lib",genes)
 Y<-Matrix::sparseMatrix(i=integer(),j=integer(),x=numeric(),dims=c(ng,length(keys0)))
 for(a in seq(1,length(id),by=3600)){
   end<-min(length(id),a+3599);q<-which(sel>=a&sel<=end);if(!length(q))next
   x<-reader(a,end)[,sel[q]-a+1,drop=FALSE]
   val<-cbind(Matrix::colSums(x),as.matrix(Matrix::t(x[ix,,drop=FALSE])))
   jj<-match(key[q],keys);u<-unique(jj);tab[u,]<-tab[u,,drop=FALSE]+rowsum(val,jj,reorder=FALSE)
   Y<-Y+x%*%Matrix::sparseMatrix(i=seq_along(q),j=di[q],x=1,dims=c(length(q),length(keys0)))
   if(a%%36000==1)message("Homeo read through ",end)
 }
 t<-cbind(info,tab);stopifnot(all(t$lib>0),sum(t$n)==length(sel))
 tot<-rowsum(t[,c("n","lib",genes)],t$donor,reorder=FALSE);tot<-tot[keys0,]
 stopifnot(same(tot[,"lib"],Matrix::colSums(Y)))
 mf<-many(c("H","P"),function(bank0){
  mm<-which(startsWith(keys0,bank0)&tot[,"n"]>=20)
  data.frame(donor=keys0[mm],tmm=as.numeric(referenceTMM(Y,mm)))
 })
 keep0(t,"Homeo_parts");keep0(mf,"Homeo_TMM")
}


# ----- 06  check -----

# Optional public data acquisition or full re-aggregation, keeping the archived results separate.
cache<-file.path(out,"Derived")
rawcheck<-function(){
 mode<-Sys.getenv("AD9_504_MODE","offline")
 stopifnot(mode%in%c("offline","download","full"))
 sunpath<-Sys.getenv("AD9_504_SUN","")
 if(mode=="offline"&&!nzchar(sunpath))return(invisible(NULL))
 opts<-oldto<-options(timeout=max(getOption("timeout"),10800));on.exit(options(oldto),add=TRUE);on.exit(options(opts))
 dir0<-Sys.getenv("AD9_504_RAW",file.path(proj,"Originals"))
 dir.create(dir0,recursive=TRUE,showWarnings=FALSE)
 dir0<-normalizePath(dir0,winslash="/")
 a<-rd("Downloads");fn<-function(k)file.path(dir0,k)
 if(mode!="offline"){
  for(i in seq_len(nrow(a))){
   path0<-fn(a$file[i])
   if(!file.exists(path0)){
    tmp<-paste0(path0,".part");message("Getting ",a$file[i])
    res<-utils::download.file(a$url[i],tmp,mode="wb",method="libcurl")
    stopifnot(res==0)
    if(!endsWith(path0,".json"))stopifnot(file.size(tmp)==a$bytes[i],unname(tools::md5sum(tmp))==a$md5[i])
    stopifnot(file.rename(tmp,path0))
   }
   ok<-unname(tools::md5sum(path0))==a$md5[i]
   if(!ok&&endsWith(path0,".json"))warning("Public catalog changed. Rechecking donor identities against the archived inputs.")
   else if(!ok)stop("Version mismatch for ",path0)
  }
 }
 if(mode=="download"&&!nzchar(sunpath))return(invisible(NULL))
 dir.create(cache,showWarnings=FALSE,recursive=TRUE)
 if(mode=="full"){
  for(i in c("Matrix","edgeR","hdf5r","jsonlite","readxl"))if(!requireNamespace(i,quietly=TRUE))stop("Missing ",i)
  path_data(dir0);leng(dir0)
  ice(fn("ice.h5ad"),fn("84ce6.json"))
  homeo_check(fn("ice.h5ad"),fn("84ce6.json"))
 }
 if(nzchar(sunpath)){
  v<-list.files(sunpath,recursive=TRUE,full.names=TRUE)
  exact<-function(n){j<-which(basename(v)==n);stopifnot(length(j)==1);v[j]}
  sun_raw(exact("PFC_raw_5ef72c790751_281a4b7ad6c2.rds"),exact("PFC_donor_counts.csv"),exact("PFC_state_library_keys.csv"))
 }
 f<-list.files(cache,pattern="[.]csv$")
 valid<-vapply(f,function(n){
  rf<-function(directory)read.csv(file.path(directory,n),check.names=FALSE,na.strings=c("","NA"))
  isTRUE(all.equal(rf(I),rf(cache),tolerance=1e-6))
 },logical(1))
 put(data.frame(file=f,match=valid),"Derived_check",audit)
 writeLines(capture.output(sessionInfo()),file.path(audit,"Upstream_session.txt"))
 if(!length(f)||!all(valid))stop("Raw verification failed. Check Derived_check.csv.")
}
rawcheck()



# ----- 07  cohort -----

# ----- Analysis populations. One row per donor unless cell explicitly identifies region and technology.
rank01<-function(x)(rank(x)-.5)/length(x)
zsc<-function(x)as.numeric(scale(x))
norm<-function(x){
 for(g in genes)x[[g]]<-x[[paste0("count_",g)]]*1e6/(x$lib*x$tmm)
 x$depth<-log2(x$lib/x$n);x$yield<-log2(x$n)
 x
}
atlas<-rd("Atlas_state");sun<-rd("Sun_state")
mm<-rd("MSSM_metadata");pm<-rd("P_libraries")
ppm<-subset(pm,state=="All")
path<-rd("SEA_path")
stateMat<-function(d,t,field){
 tt<-t[t$donor%in%d$donor,];stopifnot(!anyDuplicated(tt[c("donor","state")]))
 v<-matrix(0,nrow(d),un(tt$state),dimnames=list(d$donor,ord(tt$state)))
 v[cbind(match(tt$donor,d$donor),match(tt$state,colnames(v)))]<-tt[[field]]
 v
}
native<-function(co){
 t<-if(co=="Sun")sun else atlas
 if(co=="MSSM"){
  d<-rd("MSSM_native_TMM");k<-match(d$donor,mm$donor);j<-match(d$donor,ppm$donor)
  d$age<-mm$age[k];d$male<-as.numeric(mm$sex[k]=="male");d$dx<-as.numeric(ppm$group[j]=="AD_only")
  stopifnot(!anyNA(d),all(ppm$group[j]%in%c("Control","AD_only")))
 }else d<-subset(rd(co),min_n==20&state=="All")
 d<-d[order(d$donor,method="radix"),];d$co<-co
 for(f in c("n","lib",genes)){
  lab<-if(f%in%genes)paste0("count_",f)else f
  v<-rowSums(stateMat(d,t,f))
  if(co!="MSSM")stopifnot(same(d[[lab]],v))
  d[[lab]]<-as.numeric(v)
 }
 P<-stateMat(d,t,"n")/d$n;stopifnot(all(abs(rowSums(P)-1)<1e-10),all(d$n>=20))
 if(co=="Sun")P<-P[,paste0("MG",c(0:8,10:12))]
 if(co!="Sun")P<-P[,c("Homeo","Adapt","ADAM","Prolif","exAM")]
 a<-cbind(norm(d),as.data.frame(P))
 list(d=a,st=colnames(P),t=t[t$donor%in%d$donor,])
}
mapped<-function(sc){
 sea<-sc=="SEA";l<-if(sea)rd("S_libraries") else pm
 v<-rd(if(sea)"S_factors"else"P_factors")
 v<-v[v$scope==sc&v$min_n==20,];a<-l[match(v$id,l$id),];a$tmm<-v$tmm
 a<-a[a$state=="All",];a$cell<-paste(a$region,a$assay,sep="_")
 for(s in c("MG0","MG2")){
  b<-l[l$state==s,];k<-match(kk(a),kk(b));a[[s]]<-ifelse(is.na(k),0,b$n[k])/a$n
 }
 stopifnot(all(a$MG0+a$MG2<1.000001))
 for(g in genes)a[[paste0("count_",g)]]<-a[[paste0("umi_",g)]]
 a<-norm(a);a<-a[order(a$donor,a$cell,method="radix"),]
 if(!sea){
   a$co<-"MSSM_map";a$dx<-as.numeric(a$group=="AD_only")
   i<-match(a$donor,mm$donor);a$age<-mm$age[i];a$male<-as.numeric(mm$sex[i]=="male")
   return(list(d=a,st=c("MG0","MG2")))
 }
 e<-subset(rd("04_Expression_by_state"),scope=="SEA"&min_n==20&state=="All"&gene%in%genes&pass&n>=10)
 tab<-table(paste(e$region,e$assay,sep="_"))
 a<-a[a$cell%in%names(tab)[tab==3],]
 i<-match(paste(a$donor,a$region),paste(path$donor,path$region));stopifnot(!anyNA(i))
 a<-cbind(a,path[i,setdiff(names(path),c("donor","region"))])
 a$co<-"SEA";stopifnot(nrow(a)==577,un(a$donor)==84)
 fields<-c(genes,"MG0","MG2","depth","yield")
 b<-a;for(g in fields)b[[g]]<-ave(b[[g]],b$cell,FUN=rank01)
 # Average within assay-replicated regions first. No extra weight for two assays.
 u<-aggregate(b[fields],b[c("donor","region")],mean);z<-aggregate(u[fields],u["donor"],mean)
 z<-cbind(z,a[match(z$donor,a$donor),c("co","age","male","pmi","group","CERAD","Braak","CPS","CPS_Ab","CPS_Tau","APOE4")])
 z$n<-as.numeric(tapply(a$n,a$donor,sum)[z$donor])
 z$regions<-as.numeric(table(factor(u$donor,levels=z$donor)))
 list(d=z,st=c("MG0","MG2"),reg=a)
}
S<-list(Sun=native("Sun"),HBCC=native("HBCC"),MSSM=native("MSSM"),SEA=mapped("SEA"),MSSM_map=mapped("MSSM_clean"))
primary<-names(S)[1:4]
design<-function(a,dx=TRUE,tech=TRUE){
 co<-a$co[1];x<-cbind(constant=1,age=a$age,male=a$male)
 if(tech)x<-cbind(x,depth=a$depth,yield=a$yield)
 if(co%in%c("Sun","SEA"))x<-cbind(x,pmi=a$pmi)
 if(co=="Sun"&&tech)x<-cbind(x,batches=a$batches)
 if(dx){
   if(co=="Sun")x<-cbind(x,early=1*(a$dx=="earlyAD"),late=1*(a$dx=="lateAD"))
   else if(co=="SEA")x<-cbind(x,high=1*(a$group=="High"),intermediate=1*(a$group=="Intermediate"))
   else x<-cbind(x,dx=a$dx)
 }
 stopifnot(!anyNA(x));x
}
flow<-many(names(S),function(co){
 a<-S[[co]]$d;stopifnot(!anyDuplicated(a$donor))
 data.frame(cohort=co,n=nrow(a),nuclei=sum(a$n),age_min=min(a$age),age_med=median(a$age),age_max=max(a$age),
            AD=if(co=="Sun")sum(a$dx=="lateAD")else if(startsWith(co,"MSSM"))sum(a$dx)else NA_integer_,
            states=length(S[[co]]$st),limited=co%in%c("SEA","MSSM_map"))
})
stopifnot(all(flow$n[c(1,2,4,5)]==c(378,212,84,596)))
put(flow,"01_Populations");print(flow)
put(S$SEA$d,"02_SEA_scores")
reg<-S$SEA$reg
put(reg[,c("donor","region","assay","cell","n","MG0","MG2",genes,"depth","yield","A6E10","AT8","local_Ab","local_Tau")],"03_SEA_regional")



# ----- 08  decomp -----

# ----- Additive covariance decomposition on a common denominator.
RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(50417)
B<-2000L
cint<-function(x)as.numeric(quantile(x,c(.025,.975),names=FALSE))
rvec<-function(x,x2)sum(x*x2)/sqrt(sum(x*x)*sum(x2*x2))
part<-function(X,P,u,v,details=FALSE){
 Y<-cbind(rank(u),rank(v));Q<-qr(X);A<-qr.resid(Q,Y)
 F<-qr(cbind(X,P));E<-qr.resid(F,Y);C<-A-E
 den<-sqrt(sum(A[,1]^2)*sum(A[,2]^2))
 f<-function(a)sum(a[,1]*a[,2])/den
 r<-rvec(E[,1],E[,2]);v<-c(base=f(A),composition=f(C),residual=f(E),adjusted=r,shrink=f(A)-r)
 if(!details)return(v)
 stopifnot(abs(v[1]-v[2]-v[3])<1e-9)
 n<-nrow(X);df<-n-F$rank-1
 lev<-rowSums(qr.Q(F)[,seq_len(F$rank),drop=FALSE]^2)
 list(v=v,df=df,p=2*stats::pt(-abs(r)*sqrt(df/(1-r*r)),df),A=A,C=C,E=E,den=den,
   pred=if(max(lev)<.999999)cor(E[,1]/(1-lev),E[,2]/(1-lev))else NA_real_,
   fraction=colSums(C*C)/colSums(A*A),rank_gain=F$rank-Q$rank,
   benchmark=f(A)*(F$rank-Q$rank)/(n-Q$rank))
}
# Exact block allocations on all subsets of the same design, averaging the marginal covariances.
allocate<-function(X,P,u,v,co,g){
 groups<-if(co=="Sun")list(MG0="MG0",MG2="MG2",Marker=c("MG5","MG6","MG7","MG10"),
    Remaining=c("MG1","MG3","MG4","MG8","MG11","MG12"))else setNames(as.list(colnames(P)),colnames(P))
 K<-length(groups);comb<-as.matrix(expand.grid(rep(list(c(FALSE,TRUE)),K)))
 score<-apply(comb,1,function(i){
    if(!any(i))return(0)
    part(X,P[,unlist(groups[i]),drop=FALSE],u,v)[2]
 })
 ans<-vapply(seq_len(K),function(k){
  sub<-which(!comb[,k]);sz<-rowSums(comb[sub,,drop=FALSE])
  sum((score[sub+2^(k-1)]-score[sub])/(K*choose(K-1,sz)))
 },numeric(1))
 stopifnot(abs(sum(ans)-tail(score,1))<1e-8)
 data.frame(cohort=co,gene=g,group=names(groups),value=ans)
}
co_decomp<-function(s,g,co){
 a<-s$d;P<-as.matrix(a[s$st]);X<-design(a);u<-a[[g]];v<-a$NAMPT;n<-nrow(a)
 fit<-part(X,P,u,v,TRUE)
 b<-replicate(B,{
    j<-sample.int(n,replace=TRUE)
    part(X[j,,drop=FALSE],P[j,,drop=FALSE],u[j],v[j])
 })
 stopifnot(all(is.finite(b)))
 cols<-data.frame(cohort=co,gene=g,n=n,df=fit$df,added_rank=fit$rank_gain)
 for(j in seq_along(fit$v)){
   k<-names(fit$v)[j];iv<-cint(b[j,])
   cols[[k]]<-fit$v[j];cols[[paste0(k,"_lo")]]<-iv[1];cols[[paste0(k,"_hi")]]<-iv[2]
 }
 cols$R2_X<-fit$fraction[1];cols$R2_NAMPT<-fit$fraction[2]
 cols$p<-fit$p;cols$PRESS_r<-fit$pred;cols$df_benchmark<-fit$benchmark
 list(z=cols,dec=allocate(X,P,u,v,co,g),
      xy=data.frame(cohort=co,gene=g,donor=a$donor,base_x=fit$A[,1],base_y=fit$A[,2],
                    comp_x=fit$C[,1],comp_y=fit$C[,2],rem_x=fit$E[,1],rem_y=fit$E[,2]))
}
tmp<-unlist(lapply(names(S),function(co)lapply(pair,function(g)co_decomp(S[[co]],g,co))),recursive=FALSE)
dec<-join(lapply(tmp,"[[","z"));shap<-join(lapply(tmp,"[[","dec"));xy<-join(lapply(tmp,"[[","xy"))
dec$q8<-NA_real_;idx<-dec$cohort%in%primary;dec$q8[idx]<-p.adjust(dec$p[idx],"BH")
stopifnot(max(abs(dec$base-dec$composition-dec$residual))<1e-9)
put(dec,"04_Decomposition");put(shap,"05_State_allocations");put(xy,"06_Rank_components")
print(round(as.matrix(dec[c("base","composition","residual","adjusted","q8")]),4))
# Sensitivity to state definitions on exactly the same set of MSSM donors.
joint<-intersect(S$MSSM$d$donor,S$MSSM_map$d$donor)
mapped_test<-many(c("MSSM","MSSM_map"),function(co){
 a<-S[[co]]$d;d<-a[match(joint,a$donor),];u<-S$MSSM$d;w<-S$MSSM_map$d
 u<-u[match(joint,u$donor),];w<-w[match(joint,w$donor),]
 stopifnot(identical(u$donor,w$donor),same(u$age,w$age),same(u$male,w$male),same(u$dx,w$dx))
 many(pair,function(g)many(c("Native","Map","Both"),function(which0){
   P<-switch(which0,Native=u[S$MSSM$st],Map=w[S$MSSM_map$st],Both=cbind(u[S$MSSM$st],w[S$MSSM_map$st]))
   v<-part(design(d),as.matrix(P),d[[g]],d$NAMPT)
   data.frame(expression=co,gene=g,adjustment=which0,n=nrow(d),as.list(v))
 }))
})
put(mapped_test,"07_MSSM_same_donors")



# ----- 09  path -----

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
S0<-S$SEA$d
global0<-function(g,t,version="Primary",data=S0){
 a<-data;x<-zsc(rank(a[[g]]));y<-zsc(rank(a$NAMPT))
 Z<-design(a,dx=FALSE)
 P<-as.matrix(a[c("MG0","MG2")])
 if(version!="NoMix")Z<-cbind(Z,P)
 if(version=="APOE4")Z<-cbind(Z,apoe=a$APOE4)
 if(version=="StateSlopes")Z<-cbind(Z,P*x)
 w<-a[[t]];if(startsWith(t,"CPS"))w<-zsc(rank(w))
 w<-w-mean(w)
 cbind(data.frame(gene=g,pathology=t,model=version),fit1(y,cbind(Z,x,w),x*w))
}
glob<-fdr(many(pair,function(g)many(c("CERAD","Braak"),function(w)global0(g,w))))
put(glob,"08_SEA_global_tests")
gs<-many(c("NoMix","APOE4","StateSlopes","CPS"),function(m){
 z<-if(m=="CPS")c("CPS_Ab","CPS_Tau")else c("CERAD","Braak")
 fdr(many(pair,function(g)many(z,function(t)global0(g,t,m))))
})
put(gs,"09_SEA_alternatives")
loo<-many(pair,function(g)many(c("CERAD","Braak"),function(w){
 x<-vapply(seq_len(nrow(S0)),function(i)global0(g,w,data=S0[-i,])$beta,numeric(1))
 data.frame(gene=g,pathology=w,lo=min(x),hi=max(x))
}))
put(loo,"10_Leave_one_out")
# Marginal pathology associations. A standardized state rank score is not a cell percentage.
sing<-fdr(many(c("CERAD","Braak"),function(t)many(c(genes,"MG0","MG2"),function(g){
 X<-design(S0,dx=FALSE);x<-S0[[t]]-mean(S0[[t]])
 cbind(data.frame(pathology=t,outcome=g),fit1(zsc(rank(S0[[g]])),X,x))
})))
put(sing,"11_SEA_marginal")
# Local ranks are calculated only among complete samples within the same assay and region.
local0<-function(g,t){
 a<-reg[is.finite(reg[[t]]),];pr<-ave(a[[t]],a$cell,FUN=function(v)as.numeric(length(v)>=10&&sd(v)>0))
 a<-a[pr>0,];v<-c(g,"NAMPT","depth","yield","MG0","MG2",t)
 for(k in v)a[[k]]<-ave(a[[k]],a$cell,FUN=function(x)zsc(rank(x)))
 d<-aggregate(a[v],a[c("donor","region")],mean)
 d<-d[ave(d[[g]],d$donor,FUN=length)>=2,]
 xc<-d[[g]];w<-d[[t]];xb<-ave(xc,d$donor);wb<-ave(w,d$donor);x<-xc-xb;p<-w-wb
 Z<-model.matrix(~factor(donor)+factor(region)+depth+yield+MG0+MG2,d)
 base<-cbind(Z,x,p,x*wb,xb*p)
 cbind(data.frame(gene=g,pathology=t,regions=un(d$region),assay_rows=nrow(a)),
       fit1(d$NAMPT,base,x*p,d$donor))
}
loct<-fdr(many(pair,function(g)many(c("A6E10","AT8"),function(t)local0(g,t))))
put(loct,"12_SEA_within_donor")
locs<-fdr(many(pair,function(g)many(c("local_Ab","local_Tau"),function(t)local0(g,t))))
put(locs,"13_SEA_local_CPS")
# Compare the slope with and without full state composition. Sun also has the earlyAD interaction.
diagnosis<-function(s,g,mix=TRUE){
 a<-s$d;x<-zsc(rank(a[[g]]));y<-zsc(rank(a$NAMPT));X<-design(a)
 if(mix)X<-cbind(X,as.matrix(a[s$st]))
 if(a$co[1]=="Sun"){w<-as.numeric(a$dx=="lateAD");X<-cbind(X,early_x=x*(a$dx=="earlyAD"))}else w<-a$dx
 cbind(data.frame(cohort=a$co[1],gene=g,mix=mix),fit1(y,cbind(X,x),w*x))
}
dxmod<-many(c(TRUE,FALSE),function(m)fdr(many(c("Sun","MSSM"),function(co)many(pair,function(g)diagnosis(S[[co]],g,m)))))
put(dxmod,"14_Diagnosis")
# Grouping by clinical category is explanatory only. Direction taken from known contrasts.
grp<-many(c("Sun","MSSM"),function(co){
 a<-S[[co]]$d;d<-if(co=="Sun")a$dx else ifelse(a$dx==1,"AD","Control")
 many(ord(d),function(k){
    z<-a[d==k,]
    many(pair,function(g){
      v<-part(design(z,FALSE),as.matrix(z[S[[co]]$st]),z[[g]],z$NAMPT)
      data.frame(cohort=co,group=k,gene=g,n=nrow(z),as.list(v))
    })
 })
})
put(grp,"15_Group_estimates")
# Independent small series. Equal weight to EC and SFG ranks. No inferential P values.
lx<-norm(rd("Leng"))
b<-lx;for(g in genes)b[[g]]<-ave(b[[g]],b$region,FUN=rank01)
ld<-aggregate(b[genes],b[c("donor","Braak")],mean)
put(ld,"16_Leng_donors")
lengtab<-many(c("EC","SFG","EqualWeight"),function(k){
 z<-if(k=="EqualWeight")ld else lx[lx$region==k,]
 many(genes,function(g){
   rho<-function(x,y)cor(x,y,method="spearman")
   r<-if(g=="NAMPT")NA_real_ else rho(z[[g]],z$NAMPT)
   loo<-if(g=="NAMPT")NA_real_ else vapply(seq_len(nrow(z)),function(i)rho(z[[g]][-i],z$NAMPT[-i]),numeric(1))
   data.frame(region=k,gene=g,n=nrow(z),positive=if(k=="EqualWeight")NA_integer_ else sum(z[[g]]>0),
     rho_NAMPT=r,loo_min=min(loo),loo_max=max(loo),rho_Braak=rho(z[[g]],z$Braak))
 })
})
put(lengtab,"17_Leng_descriptive")



# ----- 10  states -----

# ----- Descriptive complement on an additive raw scale, separate from the rank analysis.
# Predict a state-only expectation for donor i from all other donors' expression by state.
# No cells are imputed in unobserved states. A state with zero weight contributes zero.
nativeC<-c("Sun","HBCC","MSSM")
roll<-function(co){
 s<-S[[co]];a<-s$d;t<-s$t;L<-stateMat(a,t,"lib")
 D<-matrix(colSums(L),nrow(L),ncol(L),byrow=TRUE)-L
 stopifnot(all(D>0),same(rowSums(L),a$lib))
 W<-L/a$lib
 Y<-M<-matrix(0,nrow(a),length(genes),dimnames=list(NULL,genes))
 for(g in genes){
  C<-stateMat(a,t,g)
  Y[,g]<-1e6*rowSums(C)/a$lib
  M[,g]<-1e6*rowSums(W*(matrix(colSums(C),nrow(C),ncol(C),byrow=TRUE)-C)/D)
 }
 X<-qr(design(a));U<-qr.resid(X,Y);V<-qr.resid(X,M);E<-U-V
 many(pair,function(g){
   den<-sqrt(sum(U[,g]^2)*sum(U[,"NAMPT"]^2))
   f<-function(x,y)sum(x[,g]*y[,"NAMPT"])/den
   b<-f(U,U);mix<-f(V,V);rem<-f(E,E);cross<-f(V,E)+f(E,V)
   stopifnot(abs(b-mix-rem-cross)<1e-9)
   data.frame(cohort=co,gene=g,total_raw=b,composition=mix,cross=cross,residual=rem,
     adjusted_raw=cor(E[,g],E[,"NAMPT"]),adjusted_rank=cor(E[,g],E[,"NAMPT"],method="spearman"))
 })
}
raw<-many(nativeC,roll);put(raw,"18_CPM_reconstruction")
# Direct same-state aggregation is exploratory. Use raw library CPM and technical controls within each state.
# Gate set on donor counts and detectability, independent of sign or magnitude.
within0<-many(nativeC,function(co){
 s<-S[[co]];a<-s$d;t<-s$t
 many(s$st,function(st){
  b<-t[t$state==st&t$n>=20,];n<-nrow(b)
  z<-a[match(b$donor,a$donor),];z$depth<-log2(b$lib/b$n);z$yield<-log2(b$n)
  many(pair,function(g){
   n1<-sum(b[[g]]>0);n2<-sum(b$NAMPT>0)
   group<-if(co=="Sun")c("nonAD","earlyAD","lateAD")else c("0","1")
   m<-min(table(factor(z$dx,levels=group)))
   req<-ceiling(if(m>10)10+.7*(m-10)-1e-12 else m)
   above<-function(k)if(n>0)sum(b[[k]]/b$lib>=10/median(b$lib))else 0
   v1<-above(g);v2<-above("NAMPT")
   ok<-n>=50&&m>=10&&min(n1,n2)>=.7*n&&min(v1,v2)>=req&&min(sum(b[[g]]),sum(b$NAMPT))>=15
   r<-df<-p<-NA_real_
   if(ok){
     X<-design(z);ee<-qr.resid(qr(X),cbind(rank(b[[g]]/b$lib),rank(b$NAMPT/b$lib)))
     df<-n-qr(X)$rank-1;r<-cor(ee)[1,2];p<-2*stats::pt(-abs(r)*sqrt(df/(1-r^2)),df)
   }
   data.frame(cohort=co,state=st,gene=g,n=n,nuclei=sum(b$n),smallest_group=m,det_g=n1,det_N=n2,above_g=v1,above_N=v2,required=req,
    ok=ok,r=r,df=df,p=p)
  })
 })
})
within0$q<-NA_real_;within0$q[within0$ok]<-p.adjust(within0$p[within0$ok],"BH")
put(within0,"19_Direct_states")
# Clinical associations of the measured fractions. A percentage point refers to the recovered nuclei.
adfrac<-fdr(many(c("Sun","MSSM"),function(co){
 s<-S[[co]];a<-s$d;X<-design(a,FALSE)
 if(co=="Sun"){X<-cbind(X,1*(a$dx=="earlyAD"));w<-as.numeric(a$dx=="lateAD");ctrl<-a$dx=="nonAD"}
 else {w<-a$dx;ctrl<-w==0}
 many(s$st,function(k){
  y<-100*a[[k]]
  cbind(data.frame(cohort=co,state=k,mean_ref=mean(y[ctrl]),mean_case=mean(y[w==1])),fit1(y,X,w))
 })
}))
put(adfrac,"20_AD_fractions")
# Additional robustness diagnostics after inspecting the primary results. No change to the primary families.
# Residualize both ranks against the same full covariate design, then reverse which is the response in the interaction.
reverse0<-fdr(many(pair,function(g)many(c("CERAD","Braak"),function(t){
 a<-S0;x<-zsc(rank(a$NAMPT));y<-zsc(rank(a[[g]]));w<-a[[t]]-mean(a[[t]])
 cbind(data.frame(gene=g,pathology=t),fit1(y,cbind(design(a,FALSE),a$MG0,a$MG2,x,w),x*w))
})))
put(reverse0,"21_Reverse_model")
# Stage-specific raw sizes and expression quality diagnostics.
gates<-many(nativeC,function(co){
 a<-S[[co]]$d;L<-a$tmm*a$lib;minn<-min(table(a$dx))
 req<-ceiling(if(minn>10)10+.7*(minn-10)-1e-12 else minn)
 many(genes,function(g){
   y<-a[[paste0("count_",g)]];k<-sum(y/L>=10/median(L))
   data.frame(cohort=co,gene=g,n=nrow(a),detected=sum(y>0),high=k,threshold=req,passed=k>=req&sum(y)>=15)
 })
})
put(gates,"22_Coverage")
# Additional check for high leverage cases and unequal state yield. Do not reinterpret the main cutoffs.
thin<-many(nativeC,function(co){
 s<-S[[co]]
 many(pair,function(g)many(c(20,50,100),function(k){
  a<-s$d[s$d$n>=k,];q<-part(design(a),as.matrix(a[s$st]),a[[g]],a$NAMPT,TRUE)
  data.frame(cohort=co,gene=g,cut=k,n=nrow(a),as.list(q$v),p=q$p)
 }))
})
put(thin,"23_Yield")



# ----- 11  home -----

# Follow-up only: Homeo passed the direct abundance screen for HAAO in two tissue banks.
# No new primary claims or test families are created. Checking the same samples using subtypes, split disjoint nuclei and TMM.
hp<-rd("Homeo_parts");hf<-rd("Homeo_TMM")
homeData<-function(co){
 a<-S[[co]]$d;t<-S[[co]]$t
 z<-t[t$state=="Homeo"&t$n>=20,];d<-a[match(z$donor,a$donor),]
 d$depth<-log2(z$lib/z$n);d$yield<-log2(z$n);d$n<-z$n
 f<-hf$tmm[match(d$donor,hf$donor)];stopifnot(!anyNA(f))
 # Sum by donor with zeros for unobserved combinations.
 val<-function(idx,field){
   w<-hp[hp$donor%in%d$donor&idx,]
   q<-tapply(w[[field]],factor(w$donor,levels=d$donor),sum,default=0)
   as.numeric(q)
 }
 for(k in c("n","lib",genes))stopifnot(same(val(rep(TRUE,nrow(hp)),k),z[[k]]))
 d$picalm<-val(hp$subtype=="Homeo_PICALM","n")/d$n
 d$tX<-z$HAAO/z$lib/f;d$tY<-z$NAMPT/z$lib/f
 d$X<-z$HAAO/z$lib;d$Y<-z$NAMPT/z$lib
 for(i in 1:2){
   q<-hp$half==i
   for(k in c("n","lib","HAAO","NAMPT"))d[[paste0(k,i)]]<-val(q,k)
 }
 d
}
home<-list(HBCC=homeData("HBCC"),MSSM=homeData("MSSM"))
hr<-many(names(home),function(co){
 a<-home[[co]]
 many(c("CPM","TMM","CPM_subtype","TMM_subtype","MIN50","A_B","B_A"),function(test){
    sel<-if(test=="MIN50")a$n>=50 else if(test%in%c("A_B","B_A"))pmin(a$n1,a$n2)>=20 else rep(TRUE,nrow(a))
    d<-a[sel,];X<-design(d)
    if(!test%in%c("CPM","TMM"))X<-cbind(X,PICALM=d$picalm)
    u<-d$X;v<-d$Y
    if(test%in%c("TMM","TMM_subtype")){u<-d$tX;v<-d$tY}
    if(test%in%c("A_B","B_A")){
      X<-cbind(design(d,tech=FALSE),d$picalm,log2(d$n1),log2(d$n2),log2(d$lib1/d$n1),log2(d$lib2/d$n2))
      if(test=="A_B"){u<-d$HAAO1/d$lib1;v<-d$NAMPT2/d$lib2}else{u<-d$HAAO2/d$lib2;v<-d$NAMPT1/d$lib1}
    }
    cr<-function(i){e<-qr.resid(qr(X[i,,drop=FALSE]),cbind(rank(u[i]),rank(v[i])));cor(e)[1,2]}
    n<-nrow(d);r<-cr(seq_len(n));iv<-cint(replicate(B,cr(sample.int(n,replace=TRUE))))
    data.frame(cohort=co,model=test,n=n,r=r,lo=iv[1],hi=iv[2])
 })
})
put(hr,"24_Homeo_checks")
home_dx<-many(c("CPM","TMM"),function(k){
 a<-home$MSSM;X<-cbind(design(a),a$picalm)
 x<-zsc(rank(if(k=="CPM")a$X else a$tX));y<-zsc(rank(if(k=="CPM")a$Y else a$tY))
 cbind(data.frame(model=k),fit1(y,cbind(X,x),a$dx*x))
})
put(home_dx,"25_Homeo_interaction")
homepoints<-many(names(home),function(k){
 a<-home[[k]]
 e<-scale(qr.resid(qr(cbind(design(a),a$picalm)),cbind(rank(a$tX),rank(a$tY))))
 data.frame(cohort=k,donor=a$donor,dx=a$dx,n=a$n,Homeo_PICALM=a$picalm,HAAO=e[,1],NAMPT=e[,2])
})
put(homepoints,"26_Homeo_ranks")



# ----- 12  plots -----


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


# ----- 13  f1 -----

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
labels1<-c("Sun","HBCC","MSSM","SEA-AD")
fig1<-function(){
 mark(1,97.7,"a","How much covariance aligns with state composition?")
 boxg(70.6,97.7,1.6,1.7,pale);tx(72,97.7,"Fitted",10.9,muted,0,2)
 boxg(81.2,97.7,.8,1.7,blue);boxg(82,97.7,.8,1.7,rust);tx(83,97.7,"Residual",10.9,muted,0,2)
 tx(1.5,93.6,"Cohort",10.9,muted,0,2);tx(15.1,93.6,"n",11,muted,.5,2)
 tx(37,93.6,"HAAO  /  NAMPT",12.3,blue,.5,4);tx(77,93.6,"AFMID  /  NAMPT",12.3,rust,.5,4)
 fx<-xx(25,91,-.7,.7)
 axis1(fx,91.3,72.6,c(-.6,-.4,-.2,0,.2,.4,.6))
 for(i in 1:4){
   y<-89.1-(i-1)*4.8;tx(1.5,y,labels1[i],11.4,ink,0,2);tx(15.1,y,flow$n[i],11,muted)
   for(j in 1:2){
     z<-dec[dec$cohort==primary[i]&dec$gene==pair[j],]
     x0<-fx(0);x1<-fx(z$composition);x2<-fx(z$base);col<-c(rust,blue)[j]
     boxg((x1+x0)/2,y,abs(x1-x0),2.65,pale);boxg((x1+x2)/2,y,abs(x2-x1),2.65,col)
     tx(if(j==1)98.5 else 18.3,y,fmt(z$base),10.6,col,if(j==1)1 else 0,2)
   }
 }
 ln(fx(0),72.6,fx(0),91.3,"white",1.8)
 tx(1.3,68.25,"Each bar sums to the baseline partial correlation. Both segments use the same denominator.",10.8,muted,0)
 lineH(66.25)
 mark(1,63.9,"b","Correlations after composition adjustment")
 tx(98.5,63.9,"Bootstrap 95% CI   /   BH across eight tests",10.5,muted,1)
 for(j in 1:2){
   o<-49.8*(j-1);col<-c(rust,blue)[j];tx(o+1.4,60.3,pair[j],11.6,col,0,4)
   tx(o+16,60.3,"r",11.2,ink,.5,4);tx(o+28.8,60.3,"95% CI",10.8,muted,.5,2);tx(o+43.6,60.3,"BH q",10.8,muted,.5,2)
   for(i in 1:4){
     z<-dec[dec$cohort==primary[i]&dec$gene==pair[j],];y<-56.65-(i-1)*3.61
     if(i%%2==1)boxg(o+25,y,48.4,3.45,paper)
     tx(o+1.45,y,labels1[i],10.9,ink,0,2);tile(o+16,y,8.15,3.45,z$adjusted,.54,3)
     tx(o+29.2,y,paste0("[",fmt(z$adjusted_lo),", ",fmt(z$adjusted_hi),"]"),10.4,ink)
     tx(o+43.6,y,codeq(z$q8),10.5,if(z$q8<.05)teal else muted,.5,if(z$q8<.05)2 else 1)
   }
 }
 ln(50,44,50,61.9)
 tx(1.3,41.85,"Sun uses 12 states, HBCC and MSSM use five subclasses, and SEA-AD uses two mapped state scores.",10.6,muted,0)
 lineH(39.8)
 mark(1,37.3,"c","Allocation by state group")
 tx(1.3,33.8,"Contributions to the fitted component",10.8,muted,0)
 for(j in 1:2){
   co<-c("Sun","MSSM")[j];o<-23.5*(j-1);t<-shap[shap$cohort==co,];l<-unique(t$group)
   tx(o+1.3,30.3,co,11.2,teal,0,2);tx(o+c(12.6,19.8),30.3,pair,9.8,ink,.5,4)
   for(i in seq_along(l)){
    y<-26.4-(i-1)*4;tx(o+1.3,y,if(j==1)c("MG0","MG2","Marker","Other")[i]else l[i],10.4,ink,0,2)
    for(k in 1:2)tile(o+c(12.6,19.8)[k],y,6.85,3.64,t$value[t$group==l[i]&t$gene==pair[k]],.2,2)
   }
 }
 tx(1.3,6.0,"Marker includes MG5, MG6, MG7 and MG10.",10.2,muted,0)
 tx(1.3,3.1,"Values average over all group orderings.",10.2,muted,0)
 ln(49.5,2,49.5,38.4)
 mark(51,37.3,"d","Two annotations in matched donors")
 tx(51.3,33.8,"MSSM expression from the five-subclass atlas",10.4,muted,0)
 tx(51.3,30.45,paste(length(joint),"donors"),10.7,teal,0,2)
 tx(c(66,75.5,85,94.1),30.45,c("Base","Map","Native","Both"),10.5,ink,.5,2)
 for(j in 1:2){
  z<-mapped_test[mapped_test$expression=="MSSM"&mapped_test$gene==pair[j],];v<-c(z$base[1],z$adjusted[c(2,1,3)])
  y<-25.9-5.6*(j-1);tx(51.3,y,pair[j],10.7,ink,0,4)
  for(k in 1:4)tile(c(66,75.5,85,94.1)[k],y,8.9,4.8,v[k],.54,3)
 }
 tx(51.3,15.1,"Base adjusts clinical and technical variables.",10.25,muted,0)
 tx(51.3,11.9,"Map adds the MG0 and MG2 fractions.",10.25,muted,0)
 tx(51.3,8.7,"Native adds the five subclass fractions to Base.",10.25,muted,0)
 tx(51.3,5.5,"Both combines the two annotation schemes.",10.25,muted,0)
}
figOut(Figs,"Figure_1_Decomposition",fig1)



# ----- 14  f2 -----

fig2<-function(){
 mark(1,97.5,"a","Interactions in the NAMPT model")
 tx(1.25,93.7,"Coefficients and BH-adjusted q values",10.7,muted,0)
 tx(c(22.1,40.8),90.2,pair,11.5,ink,.5,4)
 tx(c(17.75,26.4,36.45,45.1),87.0,c("Beta","q","Beta","q"),10.3,muted,.5,2)
 tx(1.25,87.0,"Contrast",10.3,muted,0,2)
 for(i in 1:6){
  y<-83.65-3.86*(i-1)-floor((i-1)/2)*.75
  tx(1.25,y,c("CERAD","Braak","6E10","AT8","Sun AD","MSSM AD")[i],10.3,c(teal,teal,blue,blue,purple,purple)[i],0,2)
  for(j in 1:2){
   z<-if(i<=2)glob[(j-1)*2+i,]else if(i<=4)loct[(j-1)*2+i-2,]else dxmod[(i-5)*2+j,]
   tile(c(17.75,36.45)[j],y,8.8,3.62,z$beta,.2,3)
   tx(c(26.4,45.1)[j],y,codeq(z$q),10.2,ink)
  }
  if(i%in%c(2,4))ln(1.2,y-2.28,49.3,y-2.28,faint2)
 }
 tx(1.25,59.4,"Each two-row block is a separate four-test family.",10.1,muted,0)
 ln(50.4,58.4,50.4,98.8)
 mark(52,97.5,"b","CERAD sensitivity in SEA-AD")
 tx(52.1,93.7,"AFMID interaction per plaque grade",10.7,muted,0)
 fx<-xx(71.3,91.9,-.17,.21)
 axis1(fx,90,66.4,c(-.1,0,.1,.2))
 ss0<-rbind(gs[1,],glob[1,],gs[5,],gs[9,],cbind(model="Reversed",reverse0[1,])[names(glob)])
 for(i in 1:5){
   y<-87.8-(i-1)*4.68;c0<-if(i==2)rust else if(i==5)purple else blue
   tx(52.15,y,c("No fractions","Primary","+ APOE4","+ State slopes","Reversed")[i],10.25,c0,0,2)
   ln(fx(ss0$lo[i]),y,fx(ss0$hi[i]),y,c0,1.95);pt(fx(ss0$beta[i]),y,c0,1.18,if(i==2)18 else 16)
   tx(98.95,y,fmt(ss0$beta[i]),10.1,c0,1,2)
 }
 tx(52.1,61.7,"95% intervals have no multiplicity adjustment.",10.1,muted,0)
 tx(52.1,59.1,"Reversed swaps the predictor and response.",10.1,muted,0)
 lineH(57.25)
 mark(1,54.7,"c","State proportions by diagnosis")
 tx(1.25,51.3,"Mean fraction of recovered nuclei (%)",10.5,muted,0)
 dot(33,51.3,blue,1,"white");tx(34.5,51.3,"Ref.",10.2,blue,0)
 dot(41,51.3,rust,1);tx(42.5,51.3,"AD",10.2,rust,0)
 fx<-xx(15,39,0,14)
 axis1(fx,49.1,36.0,c(0,4,8,12))
 for(i in 1:2){
   z<-adfrac[adfrac$state==c("MG4","ADAM")[i],];y<-45.8-(i-1)*6.9
   tx(1.2,y+.95,c("Sun","MSSM")[i],10.6,ink,0,2);tx(1.2,y-1.15,z$state,9.95,muted,0)
   ln(fx(z$mean_ref),y,fx(z$mean_case),y,faint2,3.7);dot(fx(z$mean_ref),y,blue,1.15,"white");dot(fx(z$mean_case),y,rust,1.15)
   tx(fx(z$mean_ref)-1.3,y,sprintf("%.1f",z$mean_ref),10.1,blue,1,2)
   tx(fx(z$mean_case)+1.3,y,sprintf("%.1f",z$mean_case),10.1,rust,0,2)
   tx(49.1,y,codeq(z$q),10.35,ink,1,2)
 }
 tx(46.4,48.6,"BH q",10.1,muted,.5,2)
 tx(1.2,31.15,"Two of 17 tests passed BH correction.",10.4,muted,0)
 ln(50.4,30,50.4,56)
 mark(52,54.7,"d","Homeo sensitivity checks")
 tx(52.2,51.3,"HAAO / NAMPT correlations",10.6,muted,0)
 tx(82.5,51.3,"MSSM",10.8,ink,.5,2);tx(93.4,51.3,"HBCC",10.8,ink,.5,2)
 for(i in 1:5){
   y<-47.4-(i-1)*3.73
   tx(52.2,y,c("Library CPM","TMM + subtype","50 nuclei + subtype","Half A vs B","Half B vs A")[i],10.45,ink,0)
   for(j in 1:2){
    q<-hr[hr$cohort==c("MSSM","HBCC")[j]&hr$model==c("CPM","TMM_subtype","MIN50","A_B","B_A")[i],]
    tile(c(82.5,93.4)[j],y,10.55,3.53,q$r,.36,3)
   }
 }
 lineH(29.15)
 mark(1,26.7,"e","HAAO and NAMPT within Homeo")
 tx(98.6,26.7,"TMM-normalized expression adjusted for subtype composition",10.45,muted,1)
 for(i in 1:2){
  co<-c("MSSM","HBCC")[i];z<-homepoints[homepoints$cohort==co,];o<-(i-1)*49.7;col<-c(blue,teal)[i]
  tx(o+1.7,23.15,co,11.4,col,0,2);tx(o+48.1,23.15,sprintf("n = %d       r = %+.3f",nrow(z),cor(z$HAAO,z$NAMPT)),10.9,col,1,2)
  fx<-xx(o+7.4,o+47.7,-3.5,3.5);fy<-xx(5.8,20.8,-3.5,3.5)
  stopifnot(all(abs(z$HAAO)<3.5),all(abs(z$NAMPT)<3.5))
  for(k in c(-2,0,2)){
    ln(fx(k),5.8,fx(k),20.8,if(k==0)faint2 else faint,1,if(k==0)2 else 1)
    ln(fx(-3.5),fy(k),fx(3.5),fy(k),if(k==0)faint2 else faint,1,if(k==0)2 else 1)
    tx(fx(k),4.45,k,9.9,muted);tx(o+6.4,fy(k),k,9.9,muted,1)
  }
  pt(fx(z$HAAO),fy(z$NAMPT),alpha1(col,.47),.68)
  b<-range(z$HAAO);curve1(fx(b),fy(b*cor(z$HAAO,z$NAMPT)),rust,2.2)
  grid::grid.text("NAMPT (SD)",(o+2.6)/100,.133,rot=90,gp=grid::gpar(col=muted,fontsize=10.4,fontface=2))
  tx(fx(0),1.9,"HAAO rank residual (SD)",10.2,muted,.5,2)
 }
}
figOut(Figs,"Figure_2_Pathology",fig2)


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
 stopifnot(length(ids)==26,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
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
 stopifnot(all(file.copy(file.path(Figs,c("Figure_1_Decomposition.png","Figure_2_Pathology.png")),
                     file.path(medias,c("image1.png","image2.png")))))
 mem<-list.files(tmpd,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
 zip_files(file.path(out,"Report","AD9_Stage5_0_4_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_4_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_4_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 26 tables. Results written to ",out)
 invisible(out)
}
  main()
})
