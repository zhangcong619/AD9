# AD9  |  R source only  |  A01
# Local input directory: AD9_Stage5_0_1/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_1.zip
# Archive SHA-256: 432d75371b6fd61fd14b370b1e05263bcfc45b6c63c91194a53b01dc39567b15
# Original R SHA-256: 33d1a9b9fe8b95f027fb7ed0b8cdc7d8f08ba15f4eddb4bc72d7013959fc6aa8
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9 | Stage 5.0.1 | SEA-AD + PsychAD. Public expression eligibility only.
# source("E:/AD9/Stage5_0_1_AD9.R", encoding="UTF-8")
#
# Default (offline): use local donor-level counts and fit-specific TMM
# factors; recalculate all coverage and eligibility tables and graphics.
# Sys.setenv(AD9_501_MODE="full") rebuilds from the pinned original H5AD files
# and three XLSX workbooks (~39.37 GB). No Synapse credentials are used.
# Sys.setenv(AD9_501_MODE="download") fetches and verifies those five files only.
# Sys.unsetenv("AD9_501_MODE") restores offline mode.
# AD9_501_RAW can point to an existing download folder. Never combine assays.
# The frozen model is a mapping tool; inferred states are not author labels.
# No between-diagnosis or between-state hypothesis test on a target is run.
local({
main<-function(){
 opt<-options(stringsAsFactors=FALSE,timeout=3600,warn=1,OutDec=".",ad9.verify_edgeR=FALSE)
 on.exit(options(opt),add=TRUE)
 root<-Sys.getenv("AD9_ROOT","E:/AD9/")
 dir.create(root,recursive=TRUE,showWarnings=FALSE)
 root<-normalizePath(root,winslash="/",mustWork=TRUE)
 prev<-setwd(root);on.exit(setwd(prev),add=TRUE)
 project<-file.path(root,"AD9_Stage5_0_1")
 I<-file.path(project,"Inputs")
 raw<-Sys.getenv("AD9_501_RAW",file.path(project,"Originals"))
 mode<-tolower(Sys.getenv("AD9_501_MODE","offline"))
 stopifnot(mode%in%c("offline","full","download"))
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="426662ba3d6db9559fa3ba018156ff7f")
    stop("Input index differs from the frozen release: ", local_index, call.=FALSE)

 files<-read.csv(file.path(I,"MD5.csv"))
 stopifnot(all(grepl("^[A-Za-z0-9_]+[.](csv|zip)$",files$file)),
    !anyDuplicated(files$file),all(file.exists(file.path(I,files$file))))
 md<-unname(tools::md5sum(file.path(I,files$file)))
 if(!identical(md,files$md5))stop("Input differs from frozen version: ",paste(files$file[md!=files$md5],collapse=", "))
 out<-file.path(project,"Rebuild",format(Sys.time(),"%Y%m%d_%H%M%S"))
 while(dir.exists(out))out<-paste0(out,"_1")
 for(s in c("Figures","Report","Results","Audit"))dir.create(file.path(out,s),recursive=TRUE,showWarnings=FALSE)
 O<-file.path(out,"Results");imgs<-file.path(out,"Figures");au<-file.path(out,"Audit")

options(stringsAsFactors=FALSE,timeout=3600,warn=1)
targets <- c("KYNU","HAAO","KMO","AFMID","QPRT")
panel <- c(targets,"NAMPT")
writeC <- function(x,p) write.csv(x,p,row.names=FALSE,na="",fileEncoding="UTF-8")
rd <- function(n) read.csv(file.path(I,n),check.names=FALSE)
un <- function(x) length(unique(x))
bind <- function(l) {y<-do.call(rbind,l);rownames(y)<-NULL;y}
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
model<-function(genes){
 co<-as.matrix(read.csv(file.path(I,"Table_S58_Model_weights.csv"),row.names=1))
 F<-rd("Table_S59_Feature_roles.csv");use<-rownames(co)[-1]
 ban<-unique(c(rd("Table_S61_Blocked_genes.csv")$excluded,F$gene[F$component!="use"]))
 stopifnot(all(panel%in%ban),!any(use%in%ban),length(use)==737,identical(use,F$gene[F$component=="use"]))
 ix<-match(use,genes);ex<-which(genes%in%ban)
 if(anyNA(ix)){
   absent<-sort(use[is.na(ix)])
   stopifnot(setequal(absent,c("TIMM23B","PFDN5","HSPA6","DDX58","POLA2")))
   co<-co[c(TRUE,!is.na(ix)),,drop=FALSE];ix<-ix[!is.na(ix)]
 }
 function(x){
   lib<-Matrix::colSums(x)-Matrix::colSums(x[ex,,drop=FALSE]);stopifnot(all(lib>0))
   z<-x[ix,,drop=FALSE];z@x<-log1p(1e4*z@x/rep(lib,diff(z@p)))
   eta<-sweep(as.matrix(Matrix::t(z)%*%co[-1,]),2,co[1,],"+")
   lab<-colnames(co)[max.col(eta,ties.method="first")]
   list(state=lab,p=1/rowSums(exp(eta-apply(eta,1,max))))
 }
}
# Aggregate all genes before normalization. Preserve raw detection counts separately.
aggr <- function(x,d,genes,pred) {
 stopifnot(all(sapply(panel,function(k)sum(genes==k)==1)),ncol(x)==nrow(d))
 key<-paste(d$donor,d$region,d$assay)
 lu<-!duplicated(key);e<-d[lu,,drop=FALSE];u<-key[lu]
 lab<-pred$state; high<-pred$p>=0.5
 j<-match(key,u)
 design<-function(idx) Matrix::sparseMatrix(i=which(idx),j=j[idx],x=rep(1,sum(idx)),dims=c(nrow(d),nrow(e)))
 stats<-list()
 for(k in c("All","MG0","MG2")){
   idx<-if(k=="All")rep(TRUE,length(j)) else lab==k
   a<-design(idx);w<-Matrix::colSums(a)>0
   if(!any(w))next
   a<-a[,w,drop=FALSE];m<-e[w,,drop=FALSE]
   y<-x%*%a;rownames(y)<-genes
   tally<-Matrix::t((x[match(panel,genes),,drop=FALSE]>0)%*%a)
   tally<-as.matrix(tally);colnames(tally)<-paste0("pos_",panel)
   m<-data.frame(m,state=k,n=as.numeric(Matrix::colSums(a)),confident=as.numeric(Matrix::crossprod(a,as.numeric(high))),tally)
   stats[[k]]<-list(y=y,meta=m)
 }
 stats
}
collapse<-function(info) {
 info<-unlist(info,recursive=FALSE,use.names=FALSE)
 meta<-bind(lapply(info,"[[","meta"));pieces<-lapply(info,"[[","y")
 while(length(pieces)>1)pieces<-lapply(split(pieces,ceiling(seq_along(pieces)/2)),function(w)do.call(cbind,unname(w)))
 z<-pieces[[1]]
 k<-with(meta,paste(donor,region,assay,state));u<-unique(k)
 a<-Matrix::sparseMatrix(i=seq_along(k),j=match(k,u),x=1,dims=c(length(k),length(u)))
 m<-meta[!duplicated(k),,drop=FALSE];num<-match("n",names(meta)):ncol(meta)
 m[,num]<-as.matrix(Matrix::crossprod(a,as.matrix(meta[,num])))
 y<-z%*%a;rownames(m)<-NULL
 stopifnot(ncol(y)==nrow(m),all(Matrix::colSums(y)>0))
 list(m=m,y=y)
}
seaData<-function(){
 h<-hdf5r::H5File$new(file.path(raw,"sea.h5ad"),"r");on.exit(h$close_all())
 gv<-function(n)readV(h,paste0("obs/",n))
 genes<-readV(h,"var/index")
 reg<-gv("Brain Region");id<-gv("Donor ID");ad<-gv("Overall AD neuropathological Change")
 met<-gv("method");ty<-gv("Supertype");keep<-gv("Used in analysis")=="True" & grepl("^Micro-PVM_(2|3)",ty)
 stopifnot(length(id)==240651,un(id)==84,un(reg)==10,!anyNA(keep))
 sheet<-function(s,i) as.data.frame(readxl::read_excel(list.files(raw,pattern=s,full.names=TRUE)[1],sheet=i,guess_max=5000))
 dn<-sheet("cohort_donor_metadata",1);stopifnot(setequal(id,dn[["Donor ID"]]))
 pa<-sheet("neuropathology",2);pa<-pa[pa[["analysis region"]]=="Grey matter",]
 cs<-sheet("global_and_local_cps",2)
 key<-paste(id,reg);p<-paste(pa[[1]],pa[[2]]);cps<-paste(cs[[1]],cs[[2]])
 stopifnot(!anyDuplicated(p),!anyDuplicated(cps))
 yes<-function(x,ii) is.finite(suppressWarnings(as.numeric(x[ii])))
 d<-data.frame(study="SEA-AD",donor=sprintf("S%03d",match(id,sort(unique(id),method="radix"))),
     region=reg,assay=met,group=ifelse(ad%in%c("Not AD","Low"),"Lower",ad),
     ab=yes(pa[["percent 6e10 positive area"]],match(key,p)),tau=yes(pa[["percent AT8 positive area"]],match(key,p)),
     local=yes(cs[["CPS_Local"]],match(key,cps)))
 flow<-aggregate(cbind(source=rep(1,length(keep)),retained=as.numeric(keep))~region+assay,d,sum)
 print(flow);g<-blk(h[["layers/UMIs"]],length(genes));predict0<-model(genes)
 z<-list()
 for(a in seq(1,length(id),by=3500)){
   b<-min(length(id),a+3499L);sel<-which(keep[a:b]);if(!length(sel))next
   x<-g(a,b)[,sel,drop=FALSE];pred<-predict0(x)
   z[[length(z)+1L]]<-aggr(x,d[sel+a-1,,drop=FALSE],genes,pred)
   if((a-1)%%35000==0)message("SEA-AD ",a,"  ",Sys.time())
 }
 out<-collapse(z);out$flow<-flow;stopifnot(sum(out$m$n[out$m$state=="All"])==sum(keep))
 out
}

# Windows-compatible explicit downloads. Only the five analysis objects are retrieved.
# Set AD9_501_RAW to reuse files. The two H5AD files are named sea.h5ad and MSSM.h5ad.
setup<-function(){
 cran<-c("hdf5r","readxl","curl","digest","Matrix","BiocManager","bit64","jsonlite")
 miss<-cran[!vapply(cran,requireNamespace,logical(1),quietly=TRUE)]
 if(length(miss))install.packages(miss,repos="https://cloud.r-project.org")
 if(!requireNamespace("edgeR",quietly=TRUE))BiocManager::install("edgeR",ask=FALSE,update=FALSE)
 stopifnot(all(vapply(c(setdiff(cran,"BiocManager"),"edgeR"),requireNamespace,logical(1),quietly=TRUE)))
}
netHandle<-function(){
 h<-curl::new_handle(followlocation=TRUE,connecttimeout=35,timeout=600)
 ca<-Sys.getenv("SSL_CERT_FILE")
 if(nzchar(ca)&&file.exists(ca))curl::handle_setopt(h,cainfo=ca)
 h
}
# SHA/MD5 source identifiers are fixed integrity checks, not effect estimates.
fileTag<-function(path,kind){
 if(kind=="MD5")return(unname(tools::md5sum(path)))
 stopifnot(kind=="S3-8MiB")
 z<-file(path,"rb");on.exit(close(z));n<-ceiling(file.size(path)/8388608)
 hx<-lapply(seq_len(n),function(i)digest::digest(readBin(z,"raw",8388608L),algo="md5",serialize=FALSE,raw=TRUE))
 paste0(digest::digest(do.call(c,hx),algo="md5",serialize=FALSE),"-",n)
}
# The server must confirm every requested byte range. Truncated files cannot pass.
batchRanges<-function(url,lo,hi,N){
  pool<-curl::new_pool(total_con=length(lo),host_con=length(lo))
  ans<-new.env(parent=emptyenv())
  put<-function(i){
    force(i);rg<-sprintf("%.0f-%.0f",lo[i],hi[i]);h<-netHandle()
    curl::handle_setopt(h,url=url,range=rg,accept_encoding="identity")
    curl::multi_add(h,done=function(z){
      ok<-z$status_code==206L && length(z$content)==hi[i]-lo[i]+1 &&
        grepl(paste0("content-range: bytes ",rg,"/",sprintf("%.0f",N)),tolower(rawToChar(z$headers)),fixed=TRUE)
      if(ok)ans[[as.character(i)]]<-z$content
    },fail=function(reason)message("Range error ",reason),pool=pool)
  }
  for(i in seq_along(lo))put(i)
  curl::multi_run(pool=pool)
  lapply(seq_along(lo),function(i)ans[[as.character(i)]])
}
pullFile<-function(url,path,N,hashkind,check){
  test<-function(nm)file.exists(nm)&&file.size(nm)==N&&identical(fileTag(nm,hashkind),check)
  if(file.exists(path)){
    if(test(path))return(invisible(path))
    stop("Existing source differs. Keep it separate and choose a fresh AD9_501_RAW folder: ",path)
  }
  part<-paste0(path,".part")
  if(N<3e6){
    z<-curl::curl_fetch_disk(url,part,handle=netHandle());stopifnot(z$status_code==200)
  }else{
    width<-16777216;con<-max(1,min(8,as.integer(Sys.getenv("AD9_501_CONNECTIONS","4"))))
    offset<-if(file.exists(part))file.size(part) else 0
    stopifnot(offset<=N,offset==N||offset%%width==0)
    while(offset<N){
      lo<-offset+(seq_len(con)-1)*width;lo<-lo[lo<N];hi<-pmin(N,lo+width)-1
      vv<-vector("list",length(lo))
      for(attempt in 1:6){
        need<-which(vapply(vv,is.null,logical(1)))
        if(!length(need))break
        if(attempt>1)Sys.sleep(min(30,2^attempt))
        vv[need]<-batchRanges(url,lo[need],hi[need],N)
      }
      if(any(vapply(vv,is.null,logical(1))))stop("Incomplete range. Rerun to resume at ",offset)
      fh<-file(part,"ab")
      tryCatch(for(b in vv)writeBin(b,fh),finally=close(fh))
      offset<-max(hi)+1
      stopifnot(file.size(part)==offset)
      if(offset%%(width*con*5)==0||offset==N)message(basename(path)," ",round(100*offset/N,1),"%")
    }
  }
  if(!test(part))stop("Integrity verification failed for ",part)
  stopifnot(file.rename(part,path))
  invisible(path)
}
acquire<-function(){
 dir.create(raw,recursive=TRUE,showWarnings=FALSE)
 s<-rd("Downloads.csv")
 for(i in seq_len(nrow(s)))pullFile(s$url[i],file.path(raw,s$file[i]),s$bytes[i],s$method[i],s$checksum[i])
 invisible(s)
}
catalog<-function(dst){
 addr<-"https://api.cellxgene.cziscience.com/curation/v1/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f"
 info<-jsonlite::fromJSON(rawToChar(curl::curl_fetch_memory(addr,netHandle())$content),simplifyVector=FALSE)
 d<-info$datasets;nm<-vapply(d,function(x)sub("_Cohort","",x$title),character(1))
 ids<-lapply(d,function(x)unique(unlist(x$donor_id)));names(ids)<-nm
 out<-do.call(rbind,lapply(seq_along(d),function(i){
   y<-d[[i]];data.frame(collection_version=info$collection_version_id,study=nm[i],version=y$dataset_version_id,
      nuclei=y$cell_count,primary=y$primary_cell_count,donors=length(ids[[i]]),bytes=y$assets[[1]]$filesize)
 }))
 writeC(out,file.path(dst,"Remote_Census.csv"))
 overlap<-outer(nm,nm,Vectorize(function(x,y)length(intersect(ids[[x]],ids[[y]]))))
 colnames(overlap)<-nm;writeC(data.frame(cohort=nm,overlap),file.path(dst,"Remote_Overlap.csv"))
 if(info$collection_version_id!=rd("PsychAD_catalog.csv")$collection_version[1])
   warning("A newer catalog exists. Original URLs are pinned. Do not silently pool new releases.")
 invisible(out)
}

# Extra metadata consistency summary. Ages remain in memory only.
depthCheck<-function(registry,donorIndex,age,L,annot,savepath){
 stopifnot(length(L)==202952,length(annot)==length(L),all(is.finite(L)),all(L>0))
 first<-match(registry$donor,sprintf("P%04d",donorIndex))
 w<-registry$has_micro
 stopifnot(!anyNA(first[w]))
 val<-data.frame(micro_nuclei=length(L),X_total=sum(L),annotated_total=sum(annot),
    median_difference=median(annot-L),median_ratio=median(L/annot),Pearson_r=cor(as.numeric(annot),L),
    median_age_AD=median(age[first[w & registry$group=="AD_only"]],na.rm=TRUE),
    median_age_Control=median(age[first[w & registry$group=="Control"]],na.rm=TRUE))
 writeC(val,file.path(savepath,"MSSM_QC.csv"))
 invisible(val)
}

# Use stable identifiers first. Nonmodel rows retain unique IDs for library-size normalization.
mapMSSM<-function(eid,sym){
 sea<-hdf5r::H5File$new(file.path(raw,"sea.h5ad"),"r");on.exit(sea$close_all())
 se<-readV(sea,"var/gene_ids");sn<-readV(sea,"var/index")
 desired<-unique(c(rd("Table_S59_Feature_roles.csv")$gene,rd("Table_S61_Blocked_genes.csv")$excluded))
 stopifnot(length(eid)==34176,!anyDuplicated(eid),all(panel%in%desired))
 expected<-se[match(desired,sn)]
 j<-match(expected,eid);how<-ifelse(is.na(j),"missing","Ensembl")
 ii<-is.na(j)&vapply(desired,function(k)sum(sym==k)==1,logical(1))
 j[ii]<-match(desired[ii],sym);how[ii]<-"unique_symbol"
 ix<-which(!is.na(j));stopifnot(!anyDuplicated(j[ix]),all(panel%in%desired[ix]))
 newname<-eid;newname[j[ix]]<-desired[ix]
 stopifnot(!anyDuplicated(newname),all(sym[match(panel,newname)]==panel))
 list(genes=newname,table=data.frame(symbol=desired,SEA_Ensembl=expected,method=how,MSSM_Ensembl=eid[j],MSSM_symbol=sym[j]))
}
psyMeta<-function(donor,AD,control,disease,older){
 ad<-as.numeric(as.character(AD));ctrl<-as.numeric(as.character(control))
 stopifnot(!anyNA(ad),!anyNA(ctrl),!anyNA(disease),!anyNA(donor))
 group<-ifelse(ad==1 & ctrl==0 & disease=="Alzheimer disease","AD_only",
        ifelse(ctrl==1 & ad==0 & disease=="normal","Control",
        ifelse(ad==1,"AD_mixed",ifelse(disease=="normal","Unconfirmed_normal","Other"))))
 data.frame(study="PsychAD",donor=sprintf("P%04d",donor),region="DLPFC",assay="MSSM",
    group=group,ab=NA,tau=NA,local=NA,older=older)
}
# A compact CSR option is provided for low-disk transports. The usual user path uses
# the pinned original file. The same R model and pseudobulk functions serve both paths.
compactReader<-function(path,ng,n){
 readPart<-function(nm,i,num,sz){
   f<-file(file.path(path,paste0("mg.",nm)),"rb");on.exit(close(f))
   seek(f,where=i*sz,origin="start")
   readBin(f,"integer",n=as.integer(num),size=sz,signed=sz==4L,endian="little")
 }
 ip<-readPart("ptr",0,2*(n+1),4L)
 stopifnot(all(ip[seq(2,length(ip),2)]==0))
 ip<-as.numeric(ip[seq(1,length(ip),2)]);stopifnot(length(ip)==n+1L,all(diff(ip)>0))
 function(a,b){
    off<-ip[a];pp<-as.integer(ip[a:(b+1L)]-off);n<-tail(pp,1)
    ii<-readPart("indices",off,n,2L);vv<-readPart("data",off,n,2L)
    stopifnot(length(vv)==n,length(ii)==n,all(vv>0),all(ii<ng))
    x<-Matrix::sparseMatrix(i=ii,p=pp,x=as.numeric(vv),index1=FALSE,dims=c(ng,length(pp)-1L))
    stopifnot(length(x@x)==n);x
 }
}
aggregatePsy<-function(d,genes,reader,ix=NULL,limit=Inf){
 pr<-model(genes);z<-list();L<-numeric(nrow(d))
 if(is.null(ix)){
   rows<-min(limit,nrow(d));by<-2800L
 }else{
   rows<-4140453L;by<-2200L
 }
 for(a in seq(1,rows,by=by)){
   b<-min(rows,a+by-1)
   if(is.null(ix)){
     use<-a:b;x<-reader(a,b)
   }else{
     use<-findInterval(a-1,ix)+seq_len(findInterval(b,ix)-findInterval(a-1,ix))
     if(!length(use))next
     x<-reader(a,b)[,ix[use]-a+1,,drop=FALSE]
   }
   x<-Matrix::drop0(x);L[use]<-Matrix::colSums(x)
   z[[length(z)+1L]]<-aggr(x,d[use,,drop=FALSE],genes,pr(x))
   if((a-1)%%(by*20)==0)message("PsychAD ",a," / ",rows,"  ",Sys.time())
 }
 obj<-collapse(z);obj$depth<-L;obj
}
psychData<-function(transport=NULL,savepath=I){
 path<-if(is.null(transport))file.path(raw,"MSSM.h5ad") else file.path(transport,"meta.h5ad")
 h<-hdf5r::H5File$new(path,"r");on.exit(h$close_all())
 fn<-function(n)readV(h,paste0("obs/",n))
 gv<-function(n)readV(h,paste0("var/",n))
 id<-fn("donor_id");ix<-which(fn("cell_type")=="microglial cell")
 stopifnot(length(id)==4140453,un(id)==1042,length(ix)==202952,
   all(fn("subclass")[ix]=="Micro"),all(fn("is_primary_data")[ix]==TRUE),
   all(fn("tissue")[ix]=="dorsolateral prefrontal cortex"))
 ref<-match(id,sort(unique(id),method="radix"))
 age_text<-as.character(fn("Age"))
 age<-suppressWarnings(as.numeric(sub("[+]$","",age_text)))
 if(all(is.na(age)))stop("Age coding changed: inspect obs/Age before analysis.")
 disease<-fn("disease");ad<-fn("AD");ctrl<-fn("Control")
 d<-psyMeta(ref,ad,ctrl,disease,age>=65)
 u<-unique(d[,c("donor","group","older")])
 stopifnot(nrow(u)==1042,sum(u$group=="Control")==273,sum(u$group=="AD_only")==350)
 u$has_micro<-u$donor%in%d$donor[ix]
 writeC(u,file.path(savepath,"P_registry.csv"))
 mgDonor<-ref[ix];d<-d[ix,];rm(id,disease,ad,ctrl,ref);gc()
 mp<-mapMSSM(gv("_index"),gv("feature_name"))
 writeC(mp$table,file.path(savepath,"MSSM_gene_map.csv"))
 if(!is.null(transport)){
   z<-aggregatePsy(d,mp$genes,compactReader(transport,length(mp$genes),length(ix)))
 } else {
   z<-aggregatePsy(d,mp$genes,blk(h[["X"]],length(mp$genes)),ix=ix)
 }
 stopifnot(sum(z$m$n[z$m$state=="All"])==length(ix),un(z$m$donor)==1040)
 depthCheck(u,mgDonor,age[ix],z$depth,fn("n_counts")[ix],savepath)
 z$depth<-NULL
 z$flow<-data.frame(region="DLPFC",assay="MSSM",source=4140453,retained=length(ix))
 z
}

# Memory-bounded exact TMM. edgeR::calcNormFactors selects the reference by
# upper quartile / library size after removing genes that are zero throughout.
# For large sets pass a fixed global reference to every block. Dividing each
# factor by the reference cancels block scaling. Recenter once over all libraries.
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

# The TMM reference is chosen within each region/assay/analysis subset.
# Both states in each matched comparison share a single TMM fit.
normalize<-function(obj,pre,only=NULL){
 m<-obj$m;y<-obj$y;genes<-rownames(y)
 stopifnot(all(panel%in%genes))
 m$id<-paste0(pre,seq_len(nrow(m)))
 m$lib<-as.numeric(Matrix::colSums(y));cc<-as.matrix(Matrix::t(y[panel,,drop=FALSE]))
 colnames(cc)<-paste0("umi_",panel);m<-cbind(m,cc)
 F<-rd("Table_S59_Feature_roles.csv");ban<-rd("Table_S61_Blocked_genes.csv")$excluded
 denom<-m$lib-Matrix::colSums(y[genes%in%ban,,drop=FALSE])
 for(k in c("v0","v2")){
   gs<-F$gene[F$component==k];stopifnot(all(gs%in%genes))
   m[[k]]<-colMeans(log2(1+1e6*sweep(as.matrix(y[gs,,drop=FALSE]),2,denom,"/")))
 }
 fac<-list()
 for(z in unique(paste(m$region,m$assay))){
  valid<-which(paste(m$region,m$assay)==z)
  scopes<-if(pre=="S")"SEA" else c("MSSM_all","MSSM_clean","MSSM_65")
  if(!is.null(only))scopes<-intersect(scopes,only)
  for(sc in scopes){
   ii<-valid
   if(sc!="SEA" && sc!="MSSM_all")ii<-ii[m$group[ii]%in%c("AD_only","Control")]
   if(sc=="MSSM_65")ii<-ii[which(m$older[ii])]
   for(cut in c(20L,10L,50L)){
    s<-ii[m$n[ii]>=cut]
    A<-s[m$state[s]=="All"]
    B<-s[m$state[s]=="MG0"];C<-s[m$state[s]=="MG2"]
    shared<-sort(intersect(m$donor[B],m$donor[C]),method="radix")
    paired<-c(B[match(shared,m$donor[B])],C[match(shared,m$donor[C])])
    for(sel in list(A,paired)){
      if(!length(sel))next
      nm<-paste0(sc,"_",z,"_",cut,"_",m$state[sel[1]])
      nf<-referenceTMM(y,sel)
      stopifnot(all(is.finite(nf)),all(nf>0),abs(mean(log(nf)))<1e-6)
      fac[[nm]]<-data.frame(scope=sc,min_n=cut,id=m$id[sel],tmm=as.numeric(nf))
      if(pre=="P")message(nm,"  n=",length(sel),"  ",Sys.time())
    }
   }
  }
  message(z," normalization finished at ",Sys.time())
 }
 list(libraries=m,factors=bind(fac),flow=obj$flow)
}
cacheNorm<-function(o,pre,path){
 a<-normalize(o,pre)
 for(n in names(a))writeC(a[[n]],file.path(path,paste0(pre,"_",n,".csv")))
 invisible(a)
}

# Pure R replay. The frozen factors are derived from all features, never the target panel alone.
scopeOK<-function(m,sc) switch(sc,SEA=m$study=="SEA-AD",MSSM_all=m$study=="PsychAD",
  MSSM_clean=m$study=="PsychAD"&m$group%in%c("AD_only","Control"),
  MSSM_65=m$study=="PsychAD"&m$group%in%c("AD_only","Control")&m$older%in%TRUE)
analyze<-function(input,output,psych=TRUE){
 dir.create(output,recursive=TRUE,showWarnings=FALSE)
 readx<-function(n)read.csv(file.path(input,n),na.strings=c("","NA"))
 result<-function(x,n)writeC(x,file.path(output,n))
 S<-readx("S_libraries.csv");S$older<-NA
 m<-S;f<-readx("S_factors.csv");flow<-readx("S_flow.csv")
 if(psych){
    P<-readx("P_libraries.csv");m<-rbind(S,P);f<-rbind(f,readx("P_factors.csv"))
    flow<-rbind(flow,readx("P_flow.csv"))
 }
 stopifnot(!anyDuplicated(m$id),all(f$id%in%m$id),all(f$tmm>0),!anyDuplicated(f[c("scope","min_n","id")]),
           !anyDuplicated(m[c("donor","region","assay","state")]),all(m$lib>0),all(m$confident<=m$n))
 for(g in panel){
    p<-m[[paste0("pos_",g)]];cnt<-m[[paste0("umi_",g)]]
    stopifnot(all((p==0)==(cnt==0)),all(cnt>=p),all(p<=m$n),all(cnt<=m$lib),all(cnt==floor(cnt)))
 }
 scopes<-unique(f$scope);a<-m[m$state=="All",]
 join<-function(k){w<-m[m$state==k,];ix<-match(paste(a$donor,a$region,a$assay),paste(w$donor,w$region,w$assay));ifelse(is.na(ix),0,w$n[ix])}
 a$n0<-join("MG0");a$n2<-join("MG2")
 stopifnot(all(a$n0+a$n2<=a$n),sum(a$n)==sum(flow$retained))
 z<-m[match(f$id,m$id),];z$min_n<-f$min_n;z$scope<-f$scope;z$L<-f$tmm*z$lib
 z$view<-ifelse(z$state=="All","All","Pair")
 z$key<-paste(z$scope,z$region,z$assay,z$min_n,z$view)
 tabs<-list();pair<-list();qcs<-list();avail<-list();bygrp<-list();detail<-list();idx<-0
 for(sc in scopes){
   aa<-a[scopeOK(a,sc),]
   for(k in c(20,10,50))for(r in split(aa,paste(aa$region,aa$assay))){
    idx<-idx+1;rk<-r$region[1];as0<-r$assay[1]
    take<-r$n>=k;both<-r$n0>=k&r$n2>=k
    meta<-data.frame(scope=sc,region=rk,assay=as0,min_n=k)
    flags<-function(v) if(!length(v))0L else if(all(is.na(v)))NA_integer_ else sum(v%in%TRUE)
    avail[[idx]]<-data.frame(meta,donors=nrow(r),nuclei=sum(r$n),n0=sum(r$n0),n2=sum(r$n2),
     overall=sum(take),MG0=sum(r$n0>=k),MG2=sum(r$n2>=k),paired=sum(both),
     overall_Ab=flags(r$ab[take]),overall_tau=flags(r$tau[take]),overall_both=flags((r$ab&r$tau)[take]),
     paired_Ab=flags(r$ab[both]),paired_tau=flags(r$tau[both]),paired_both=flags((r$ab&r$tau)[both]),
     paired_CPS=flags(r$local[both]))
    bygrp[[idx]]<-bind(lapply(split(seq_len(nrow(r)),r$group),function(ii)
      data.frame(meta,group=r$group[ii[1]],donors=length(ii),overall=sum(take[ii]),paired=sum(both[ii]))))
    for(view in c("All","Pair")){
      key<-paste(sc,rk,as0,k,view);d<-z[z$key==key,]
      wanted<-r$donor[if(view=="All")take else both]
      stopifnot(nrow(d)==length(wanted)*if(view=="All")1 else 2,all(d$n>=k))
      if(!length(wanted)){
        if(view=="Pair")pair[[key]]<-data.frame(meta,gene=panel,n=0,required=NA,above0=NA,above2=NA,both_above=NA,both_detected=NA,any_detected=NA,pass0=NA,pass2=NA,pass=NA,above16_both_states=NA)
        next
      }
      states<-if(view=="All")"All" else c("MG0","MG2")
      DD<-lapply(states,function(k0){t<-d[d$state==k0,];stopifnot(setequal(t$donor,wanted));t[match(wanted,t$donor),]})
      # The all-diagnosis PsychAD group is a technical screen, not a case-control design.
      groups<-DD[[1]]$group
      sm<-if(sc=="MSSM_all")length(groups) else min(table(groups))
      req<-ceiling(if(sm>10)10+0.7*(sm-10)-1e-12 else sm)
      calc<-function(t){
        cut<-1e7/median(t$L);cnt<-as.matrix(t[,paste0("umi_",panel)])
        pos<-as.matrix(t[,paste0("pos_",panel)])
        cpm<-cnt*1e6/t$L;hi<-cpm>=cut
        tbl<-data.frame(meta[rep(1,length(panel)),],state=t$state[1],gene=panel,n=nrow(t),
           nuclei=sum(t$n),positive_nuclei=colSums(pos),pooled_pct=100*colSums(pos)/sum(t$n),
           median_donor_pct=100*apply(pos/t$n,2,median),total=colSums(cnt),nonzero=colSums(cnt>0),
           median_CPM=apply(cpm,2,median),min_group=sm,required=req,cutoff=cut,above=colSums(hi),
           pass=colSums(hi)>=req & colSums(cnt)>=15,row.names=NULL)
        if(isTRUE(getOption("ad9.verify_edgeR",FALSE))){
           gi<-if(sc=="MSSM_all")rep("screen",length(groups))else groups
           fit<-edgeR::filterByExpr(base::t(cnt),lib.size=t$L,group=gi,min.count=10,min.total.count=15,large.n=10,min.prop=.7)
           stopifnot(identical(as.logical(fit),as.logical(tbl$pass)))
        }
        list(tab=tbl,det=cnt>0,hi=hi)
      }
      values<-lapply(DD,calc);tabs[[key]]<-bind(lapply(values,"[[","tab"))
      if(view=="Pair"){
        x<-values[[1]];y<-values[[2]];u<-DD[[1]];v<-DD[[2]]
        stopifnot(identical(u$donor,v$donor),identical(u$group,v$group))
        qcs[[key]]<-data.frame(meta,n=nrow(u),conf_MG0=sum(u$confident)/sum(u$n),conf_MG2=sum(v$confident)/sum(v$n),
            held0=median(v$v0-u$v0),held2=median(v$v2-u$v2),direction0=sum(v$v0<u$v0),direction2=sum(v$v2>u$v2))
        pair[[key]]<-data.frame(meta[rep(1,length(panel)),],gene=panel,n=nrow(u),required=req,
           above0=x$tab$above,above2=y$tab$above,both_above=colSums(x$hi&y$hi),
           both_detected=colSums(x$det&y$det),any_detected=colSums(x$det|y$det),
           pass0=x$tab$pass,pass2=y$tab$pass,pass=x$tab$pass & y$tab$pass,
           above16_both_states=x$tab$above>=16 & y$tab$above>=16,row.names=NULL)
        if(k==20){
          detail[[key]]<-bind(lapply(seq_along(panel),function(j)data.frame(scope=sc,donor=u$donor,region=rk,assay=as0,gene=panel[j],
              detected_both=x$det[,j]&y$det[,j],above_both=x$hi[,j]&y$hi[,j],local_both=u$ab&u$tau)))
        }
      }
    }
   }
 }
 A<-bind(avail);Q<-bind(qcs);T<-bind(tabs);P<-bind(pair);B<-bind(bygrp);D<-bind(detail)
 U<-bind(lapply(split(D,list(D$scope,D$gene),drop=TRUE),function(x)
   data.frame(scope=x$scope[1],gene=x$gene[1],libraries_paired=nrow(x),distinct_donors=un(x$donor),
    detected_both=un(x$donor[x$detected_both]),above_both=un(x$donor[x$above_both]),
    above_both_with_local=if(x$scope[1]=="SEA")un(x$donor[x$above_both & x$local_both]) else NA)))
 H<-subset(D,scope=="SEA"&gene==targets[1]);H$set<-paste(H$region,H$assay,sep="_")
 J<-as.matrix(table(H$donor,H$set)>0);J<-data.frame(stratum=colnames(J),crossprod(J*1),check.names=FALSE)
 v<-subset(T,gene=="NAMPT"&min_n==20&region%in%c("DFC","MTG")&assay=="10Xv3.1"&state!="All")
 ref<-rd("NAMPT_check.csv");v<-v[match(paste(ref$analysis,ref$state),paste(paste0(v$region,"_20"),v$state)),]
 check<-data.frame(analysis=ref$analysis,state=ref$state)
 for(nm in c("n","required","cutoff","above","nonzero","total","pass")){
    check[[paste0(nm,"_archived")]]<-ref[[nm]];check[[paste0(nm,"_actual")]]<-v[[nm]]
    stopifnot(isTRUE(all.equal(v[[nm]],ref[[nm]],tolerance=1e-6,check.attributes=FALSE)))
 }
 result(flow,"01_Nucleus_flow.csv");result(A,"02_Eligibility.csv");result(B,"03_Group_sizes.csv")
 result(T,"04_Expression_by_state.csv");result(P,"05_Paired_gate.csv");result(U,"06_Unique_donors_MIN20.csv")
 result(Q,"07_Heldout_mapping_QC.csv");result(J,"08_SEA_paired_overlap.csv");result(check,"09_Archive_check.csv")
 result(subset(P,min_n==20 & gene%in%targets),"10_Main_pair_coverage.csv")
 result(subset(T,min_n==20 & gene%in%targets & state=="All"),"11_Main_overall_coverage.csv")
 # Donor counts by group, thresholds always computed on the full analysis subset.
 G<-bind(lapply(split(subset(z,min_n==20),subset(z,min_n==20)$key),function(t){
   bind(lapply(split(t,t$state),function(s){
     cut<-1e7/median(s$L)
     bind(lapply(split(s,s$group),function(b){
       cnt<-as.matrix(b[,paste0("umi_",panel)])
       data.frame(scope=t$scope[1],region=t$region[1],assay=t$assay[1],state=b$state[1],group=b$group[1],
         gene=panel,n=nrow(b),nonzero=colSums(cnt>0),above=colSums(cnt*1e6/b$L>=cut),row.names=NULL)
     }))
   }))
 }))
 result(G,"12_Coverage_by_group.csv")
 invisible(list(A=A,Q=Q,T=T,P=P,B=B,U=U,J=J,G=G))
}

# Joint completeness (do not select only expressed donors in a future effect model).
extra<-function(I,O,res){
 s<-rd("S_libraries.csv");s$older<-NA
 p<-rd("P_libraries.csv");u<-rd("P_registry.csv");p$older<-as.logical(p$older)
 m<-rbind(s,p);f<-rbind(rd("S_factors.csv"),rd("P_factors.csv"))
 rawtab<-bind(lapply(c("SEA","MSSM_all","MSSM_clean","MSSM_65"),function(sc){
   x<-m[scopeOK(m,sc) & m$state=="All",];y<-as.matrix(x[,paste0("pos_",targets)]);y2<-as.matrix(x[,paste0("umi_",targets)])
   data.frame(scope=sc,gene=targets,donors=un(x$donor),units=nrow(x),nuclei=sum(x$n),detected_nuclei=colSums(y),
      pct_pooled=100*colSums(y)/sum(x$n),total_UMI=colSums(y2),any_detected=vapply(1:5,function(i)un(x$donor[y[,i]>0]),integer(1)),row.names=NULL)
 }))
 writeC(rawtab,file.path(O,"15_Nuclear_detection.csv"))
 writeC(bind(lapply(split(u,u$group),function(b){
   data.frame(group=b$group[1],registered=nrow(b),age_unknown=sum(is.na(b$older)),age65=sum(b$older%in%TRUE),with_micro=sum(b$has_micro),
    age65_with_micro=sum(b$older%in%TRUE & b$has_micro))
 })),file.path(O,"16_MSSM_registry.csv"))
 f<-subset(f,min_n==20);z<-m[match(f$id,m$id),];z$L<-z$lib*f$tmm;z$scope<-f$scope
 x<-subset(z,state!="All")
 joint<-bind(lapply(split(x,paste(x$scope,x$region,x$assay)),function(a){
    d<-a[a$state=="MG0",];e<-a[a$state=="MG2",];e<-e[match(d$donor,e$donor),];stopifnot(identical(d$donor,e$donor))
    k<-function(o)as.matrix(o[,paste0("umi_",targets)])*median(o$L)/o$L
    v<-pmin(k(d),k(e));u<-v>=10
    data.frame(scope=d$scope[1],region=d$region[1],assay=d$assay[1],pairs=nrow(d),
       all5_detected=sum(rowSums(v>0)==5),all5_above=sum(rowSums(u)==5),
       genes4plus_above=sum(rowSums(u)>=4),KYNU_HAAO_above=sum(u[,1]&u[,2]),at_least1_above=sum(rowSums(u)>0))
 }))
 writeC(joint,file.path(O,"14_Joint_panel_MIN20.csv"))
 summary<-bind(lapply(split(subset(res$P,scope=="SEA"&gene%in%targets),list(subset(res$P,scope=="SEA"&gene%in%targets)$min_n,subset(res$P,scope=="SEA"&gene%in%targets)$gene),drop=TRUE),function(b){
    w<-b[b$n>0,]
    data.frame(gene=b$gene[1],min_n=b$min_n[1],strata_all=nrow(b),strata_paired=nrow(w),pass_states=sum(w$pass),
      strata16_each=sum(w$above16_both_states),eligible_records=sum(w$n),joint_above_records=sum(w$both_above))
 }))
 writeC(summary,file.path(O,"17_SEA_sensitivity.csv"))
 invisible(summary)
}

# Vector PDF and print-quality PNG. Charted points come from output tables only.
ink<-"#153044";muted<-"#4A6474";teal<-"#00796E";blue<-"#356594";rust<-"#BB4B2D";purple<-"#745383"
faint<-"#DFE8EB";paper<-"#F4F8F9"
tx<-function(x,y,s,sz=11,col=ink,adj=.5,font=1) grid::grid.text(s,x/100,y/100,just=c(adj,.5),gp=grid::gpar(col=col,fontsize=sz,fontface=font,fontfamily="sans"))
boxg<-function(x,y,w,h,c)grid::grid.rect(x/100,y/100,w/100,h/100,gp=grid::gpar(fill=c,col=NA))
ln<-function(x,y,b=x,t=y,col=faint,lwd=1,lty=1)grid::grid.segments(x/100,y/100,b/100,t/100,gp=grid::gpar(col=col,lwd=lwd,lty=lty,lineend="butt"))
dot<-function(x,y,c,r=1.3,fill=c)grid::grid.circle(x/100,y/100,r=grid::unit(r,"mm"),gp=grid::gpar(col=c,fill=fill,lwd=1))
mark<-function(x,y,a,s){tx(x,y,a,18,teal,0,2);tx(x+2.6,y,s,14.7,ink,0,2)}
figOut<-function(dir,nm,fun,W=10.2,H=6.05){
 dir.create(dir,showWarnings=FALSE,recursive=TRUE)
 for(dev in c("pdf","png")){
   where<-file.path(dir,paste0(nm,".",dev))
   if(dev=="pdf"){
     if(capabilities("cairo"))grDevices::cairo_pdf(where,W,H) else grDevices::pdf(where,W,H,useDingbats=FALSE)
   }else grDevices::png(where,width=W,height=H,units="in",res=360,type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"))
   tryCatch({grid::grid.newpage();fun()},finally=grDevices::dev.off())
 }
}
plotSEA<-function(r){
 a<-subset(r$A,scope=="SEA"&min_n==20)
 a<-a[order(match(a$assay,c("10Xv3.1","10xV3.1_HT","10xMulti")),-a$paired,a$region),]
 p<-subset(r$P,scope=="SEA"&min_n==20)
 colfun<-grDevices::colorRampPalette(c("#F2F6F8","#D9EDE9","#82CFC1","#258F84","#005B57"))(101)
 mark(1,95.2,"a","Eligible donors");mark(40.5,95.2,"b","Donors above threshold in both states")
 boxg(2.1,88.9,2.1,2,"#BCD4E9");tx(4,88.9,"All states pooled",10.6,muted,0)
 boxg(21.7,88.9,2.1,2,blue);tx(23.5,88.9,"MG0 and MG2",10.6,muted,0)
 for(i in 0:100)boxg(40.8+i*.155,88.9,.174,2.5,colfun[i+1])
 tx(57.5,88.9,"0 to 100% of pairs",10.6,muted,0)
 dot(77.5,88.9,rust,.94);tx(78.8,88.9,"Both state filters passed",10.5,muted,0)
 cols<-seq(45,86,length.out=5)
 tx(1,82.7,"Assay",11,ink,0,2);tx(10.6,82.7,"Region",11,ink,0,2)
 tx(23.5,82.7,"Donors",11,ink,.5,2);tx(35.1,82.7,"All / Pair",10.8,ink,.5,2)
 for(j in seq_along(cols))tx(cols[j],82.7,targets[j],11.8,ink,.5,4)
 tx(95.4,82.7,"Pathology",10.7,ink,.5,2)
 ln(1,79.4,99,79.4);y0<-76.2
 for(i in seq_len(nrow(a))){
   h<-a[i,];y<-y0-(i-1)*5.06-ifelse(i>3,1.6,0)-ifelse(i>6,1.6,0)
   if(i%in%c(4,7))ln(1,y+3.35,99,y+3.35)
   if(i%in%c(1,4,7))tx(1,y,c("v3.1","v3.1 HT","Multi")[match(i,c(1,4,7))],10.8,muted,0,2)
   tx(11,y,h$region,11.4,ink,0,2)
   for(j in 1:2){
     size<-c(h$overall,h$paired)[j]/84*13
     if(size>0)boxg(17+size/2,y,size,c(2.8,1.55)[j],c("#BCD4E9",blue)[j])
   }
   tx(35.1,y,sprintf("%d / %d",h$overall,h$paired),10.7,ink)
   for(j in seq_along(cols)){
     w<-p[p$region==h$region & p$assay==h$assay & p$gene==targets[j],];stopifnot(nrow(w)==1)
     u<-w$both_above/w$n
     boxg(cols[j],y,9.92,4.67,if(is.na(u))"#F6F6F6" else colfun[1+round(100*u)])
     tx(cols[j],y,if(w$n)paste0(w$both_above,"/",w$n)else "NA",10.6,if(!is.na(u)&&u>=.68)"white" else ink,.5,if(isTRUE(w$pass))2 else 1)
     if(isTRUE(w$pass)){dot(cols[j]+3.97,y+1.15,"white",1);dot(cols[j]+3.97,y+1.15,rust,.7)}
   }
   tx(95.6,y,if(!h$paired)"NA" else if(h$region=="LEC")"0" else h$paired_both,11,if(h$region=="LEC")rust else muted)
 }
 ln(1,9,99,9)
 tx(1,6,"All requires at least 20 nuclei overall. Pair requires at least 20 per state. Pathology counts pairs with local 6E10 and AT8 data.",10.1,muted,0)
 tx(1,2.4,"Filters use state-specific donor counts. The fractions require the same donor to pass twice. NA indicates no eligible pair.",10.1,muted,0)
}
# Counts as a function of nucleus-yield requirements. No outcome or fold change is used.
profileP<-function(I){
 p<-read.csv(file.path(I,"P_libraries.csv"));reg<-read.csv(file.path(I,"P_registry.csv"))
 u<-subset(reg,group%in%c("Control","AD_only"))
 extract<-function(k){a<-p[p$state==k,];v<-a$n[match(u$donor,a$donor)];v[is.na(v)]<-0;v}
 n<-pmin(extract("MG0"),extract("MG2"))
 bind(lapply(c("Control","AD_only"),function(g){
   w<-n[u$group==g];data.frame(group=g,n=length(w),minimum=seq_len(80),paired=vapply(1:80,function(i)sum(w>=i),integer(1)))
 }))
}
plotP<-function(r,prof){
 mark(1,95,"a","Paired yield by diagnosis");mark(53,95,"b","Expression coverage")
 groups<-c("Control","AD_only");cl<-c(blue,rust);x0<-function(n)7+n*0.493;y0<-function(n)54+n*.089
 for(i in 0:3){
   y<-y0(i*100);ln(7,y,46.5,y);tx(5.9,y,as.character(i*100),10.4,muted,1)
 }
 for(i in c(0,20,40,60,80)){
   tx(x0(i),50.5,i,10.4,muted)
   if(i==20)ln(x0(i),54,x0(i),86,ink,1.3,2)
 }
 for(k in 1:2){
    g<-prof[prof$group==groups[k],]
    xx<-c(0,g$minimum);yy<-c(g$n[1],g$paired);stopifnot(length(xx)==length(yy),yy[21]==subset(r$B,scope=="MSSM_clean"&min_n==20&group==groups[k])$paired)
    grid::grid.lines(x=x0(rep(xx,each=2)[-1])/100,y=y0(head(rep(yy,each=2),-1))/100,gp=grid::gpar(col=cl[k],lwd=2.4,linejoin="round"))
    dot(x0(20),y0(yy[21]),cl[k],1.3)
    x<-c(6,27)[k];ln(x,89.1,x+3,89.1,cl[k],2.6)
    tx(x+4,89.1,sprintf("%s  %d/%d",c("Control","AD only")[k],yy[21],g$n[1]),10.6,cl[k],0,2)
 }
 tx(26.7,45.5,"Minimum nuclei per state",11.1,ink,.5,2)
 tx(1,85.8,"n",11,muted,0,3)
 w<-subset(r$P,scope=="MSSM_clean" & min_n==20);w<-w[match(targets,w$gene),]
 v<-subset(r$P,scope=="MSSM_65" & min_n==20);v<-v[match(targets,v$gene),]
 for(i in 1:3){
   x<-c(54.5,67.5,80.5)[i];dot(x,89,c(blue,teal,ink)[i],1.2,if(i==3)"white"else c(blue,teal)[i]);tx(x+1.7,89,c("MG0","MG2","Both states")[i],10.5,muted,0)
 }
 xp<-function(s)62+s*26
 for(j in c(0,.5,1)){ln(xp(j),53,xp(j),84);tx(xp(j),50.5,paste0(j*100,"%"),10.3,muted)}
 for(j in seq_len(5)){
    y<-81-(j-1)*6.15;h<-w[j,];m<-c(h$above0,h$above2,h$both_above)/h$n
    tx(53,y,h$gene,11.3,ink,0,4);ln(xp(min(m)),y,xp(max(m)),y,"#ADC2C8",2)
    for(k in 1:3)dot(xp(m[k]),y+c(.85,-.85,0)[k],c(blue,teal,ink)[k],1.1,if(k==3)"white" else c(blue,teal)[k])
    tx(99,y,paste0(h$both_above,"/",h$n),10.5,ink,1,2)
 }
 tx(75,45.5,"Share of eligible pairs",11.1,ink,.5,2)
 ln(1,41,99,41);mark(1,36.8,"c","Both states above threshold at different nuclear yields")
 cols<-seq(40,92,length.out=5)
 for(j in 1:5)tx(cols[j],30.6,targets[j],11.2,ink,.5,4)
 for(i in 1:4){
   y<-30-i*5;rr<-subset(r$P,scope==if(i==4)"MSSM_65" else "MSSM_clean")
   rr<-rr[rr$min_n==c(10,20,50,20)[i],];rr<-rr[match(targets,rr$gene),]
   tx(1,y,c("10 per state","20 per state","50 per state","20 per state, age 65+")[i],11,if(i==2)teal else ink,0,if(i==2)2 else 1)
   tx(30,y,paste0("n = ",rr$n[1]),10.1,muted,1)
   for(j in 1:5){
     z<-rr$both_above[j]/rr$n[j]
     boxg(cols[j],y,12.7,4.6,if(!is.finite(z))paper else grDevices::colorRampPalette(c("#F2F6F8","#C4E6E1","#006F68"))(101)[round(z*100)+1])
     tx(cols[j],y,if(is.finite(z))sprintf("%d  (%.0f%%)",rr$both_above[j],100*z) else "NA",10.1,
        if(is.finite(z)&&z>.81)"white"else ink,.5,if(i==2)2 else 1)
   }
 }
 tx(1,4.4,"AD only requires an isolated AD label. Controls require both the normal label and the source control flag.",10.1,muted,0)
 tx(1,1.4,"Counts show assay coverage. No disease effect or directional test was performed.",10.1,muted,0)
}

    # 10. Portable ZIP writer for DOCX and a complete rerun archive. The R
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

 if(mode!="offline"){
   setup()
   tryCatch(catalog(au),error=function(e)message("Live catalog unavailable. Fixed asset URLs are retained. ",conditionMessage(e)))
   acquire()
   if(mode=="download"){message("Verified downloads in ",raw);return(invisible(raw))}
   options(ad9.verify_edgeR=TRUE)
   fresh<-file.path(out,"Derived");dir.create(fresh)
   tmp<-seaData();cacheNorm(tmp,"S",fresh);rm(tmp);gc()
   tmp<-psychData(savepath=fresh);cacheNorm(tmp,"P",fresh);rm(tmp);gc()
   # Only derived CSV inputs are read from the new output directory.
   dataDir<-fresh
 } else dataDir<-I
 r<-analyze(dataDir,O)
 prof<-profileP(dataDir)
 writeC(prof,file.path(O,"13_PsychAD_yield.csv"));extra(dataDir,O,r)
 figOut(imgs,"SEA_AD_coverage",function()plotSEA(r));figOut(imgs,"PsychAD_MSSM_coverage",function()plotP(r,prof))
 checkDir<-tempfile("ref");dir.create(checkDir);on.exit(unlink(checkDir,recursive=TRUE),add=TRUE)
 frozen<-file.path(I,"Reference.zip")
 mem<-utils::unzip(frozen,list=TRUE)$Name
 stopifnot(length(mem)==17,all(grepl("^[A-Za-z0-9_]+[.]csv$",mem)))
 utils::unzip(frozen,exdir=checkDir)
 canonical<-function(path){
   v<-read.csv(path,na.strings=c("","NA"),check.names=FALSE)
   k<-v[!vapply(v,is.numeric,logical(1))]
   if("min_n"%in%names(v))k$minimum<-v$min_n
   if("minimum"%in%names(v))k$minimum<-v$minimum
   if("stratum"%in%names(v))v<-v[,sort(names(v),method="radix")]
   if(ncol(k))v<-v[do.call(order,c(unname(as.list(k)),list(method="radix"))),,drop=FALSE]
   rownames(v)<-NULL;v
 }
 compare<-data.frame(file=mem,matches=vapply(mem,function(nm)
   isTRUE(all.equal(canonical(file.path(checkDir,nm)),canonical(file.path(O,nm)),tolerance=1e-7,check.attributes=TRUE)),logical(1)))
 writeC(compare,file.path(au,"Reference_comparison.csv"))
 writeLines(c(paste("mode",mode),capture.output(sessionInfo())),file.path(au,"Session.txt"))
 if(!all(compare$matches)){
   message("Tables saved. The frozen report text was not reused because some tables changed. See ",au)
   return(invisible(out))
 }
 w<-tempfile("doc");dir.create(w);on.exit(unlink(w,recursive=TRUE),add=TRUE)
 utils::unzip(file.path(I,"Report_layout.zip"),exdir=w)
 dir.create(file.path(w,"word","media"),showWarnings=FALSE)
 stopifnot(all(file.copy(file.path(imgs,c("SEA_AD_coverage.png","PsychAD_MSSM_coverage.png")),
    file.path(w,"word","media",c("image1.png","image2.png")))))
 members<-list.files(w,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
 dest<-file.path(out,"Report","AD9_Stage5_0_1_Report_CN.docx")
 zip_files(dest,file.path(w,members),members)
 filesOut<-list.files(out,recursive=TRUE)
 src<-file.path(root,"Stage5_0_1_AD9.R")
 hasR<-file.exists(src)
 zip_files(file.path(out,"AD9_Stage5_0_1_Rebuild.zip"),
     c(file.path(out,filesOut),if(hasR)src),c(filesOut,if(hasR)basename(src)))
 message("Verified ",nrow(compare)," reference tables. Output: ",out)
 invisible(out)
}
  main()
})
