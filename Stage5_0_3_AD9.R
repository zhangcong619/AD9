# AD9  |  R source only  |  A03
# Local input directory: AD9_Stage5_0_3/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_3.zip
# Archive SHA-256: 7f91b3c6af6b66c495f17e7aef2033e6f4942dc6d7c05bcce5fe6eddef9c4c87
# Original R SHA-256: 4ec698b043573eb4cea5689d7d443732817d6277cb83b11370bbed12e1403e2e
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9  | Stage 5.0.3  |  AFMID and NAMPT across cohorts and cell states
# source("E:/AD9/Stage5_0_3_AD9.R", encoding="UTF-8")
# Standard R >= 4.3, with Cairo. Requires no network or R packages by default.
# Optional: set AD9_503_MODE=full for original HBCC / GEO re-aggregation and verification.
# This mode needs Matrix, hdf5r, jsonlite and edgeR. AD9_503_RAW sets the download cache.
# AD9_503_SUN may point to the extracted Sun v3.1 folder for an optional checkpoint cross-check.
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
 proj<-file.path(root,"AD9_Stage5_0_3")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="ebfd0665830ff62463355d786f59dd6e")
    stop("Input index differs from the frozen release: ", local_index, call.=FALSE)

 mf<-read.csv(file.path(I,"MD5.csv"))
 stopifnot(all(grepl("^[A-Za-z0-9_]+[.](csv|zip)$",mf$file)),!anyDuplicated(mf$file))
 bad<-which(is.na(match(mf$md5,unname(tools::md5sum(file.path(I,mf$file))))))
 if(length(bad)||!identical(mf$md5,unname(tools::md5sum(file.path(I,mf$file)))))stop("Inputs changed. Use a fresh output root.")
 out<-file.path(proj,"Rebuild",format(Sys.time(),"%Y%m%d_%H%M%S"))
 while(dir.exists(out))out<-paste0(out,"_1")
 for(n in c("Results","Figures","Report","Audit"))dir.create(file.path(out,n),recursive=TRUE)
 O<-file.path(out,"Results");Figs<-file.path(out,"Figures");audit<-file.path(out,"Audit")


# ----- 01  helpers -----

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


# ----- 02  pre -----

genes<-c("AFMID","HAAO","NAMPT")
ids<-setNames(c("ENSG00000183077","ENSG00000162882","ENSG00000105835"),genes)
rowbind<-function(a){out<-do.call(rbind,unname(a));rownames(out)<-NULL;out}
stash<-function(x,n)write.csv(x,file.path(cache,paste0(n,".csv")),row.names=FALSE,na="")
sp<-function(i,j,d)Matrix::sparseMatrix(i=i,j=j,x=1,dims=d)
summarize_counts<-function(y,meta,tgt=genes){
 stopifnot(ncol(y)==nrow(meta),all(tgt%in%rownames(y)))
 z<-as.data.frame(as.matrix(Matrix::t(y[tgt,,drop=FALSE])))
 names(z)<-paste0("count_",genes)
 meta$lib<-as.numeric(Matrix::colSums(y))
 stopifnot(all(meta$lib>0))
 meta$tmm<-if(ncol(y)>1)as.numeric(edgeR::calcNormFactors(as.matrix(y),method="TMM")) else 1
 cbind(meta,z)
}
collapse_nuclei<-function(y,v,n,k,whichState,meta){
 a<-which(n>=k);if(!length(a))return(NULL)
 mm<-meta[match(v[a],meta$donor),];mm$n<-n[a];mm$state<-whichState;mm$min_n<-k
 summarize_counts(y[,a,drop=FALSE],mm)
}
newHB<-function(path,bank){
 h<-hdf5r::H5File$new(path,"r");on.exit(h$close_all())
 obs<-function(x)readV(h,paste0("obs/",x))
 source0<-obs("Source");id<-obs("donor_id");d<-obs("development_stage");g<-obs("subclass")
 typ<-obs("cell_type");sex<-obs("sex");diag<-obs("disease")
 banks<-jsonlite::fromJSON(bank,simplifyVector=FALSE)$datasets
 bankids<-function(name)unlist(banks[[which(vapply(banks,function(a)a$title==paste0(name,"_Cohort"),logical(1)))]]$donor_id)
 map<-data.frame(bank=c("HBCC","MSSM","RADC"),src=c("H","M","R"))
 for(j in seq_len(nrow(map))){
   q<-source0==map$src[j];stopifnot(all(q==(id%in%bankids(map$bank[j]))))
   map$all[j]<-length(unique(id[q]));map$MG[j]<-sum(q & typ=="microglial cell");map$PVM[j]<-sum(q&typ=="perivascular macrophage")
 }
 stopifnot(identical(map$all,c(295L,1022L,152L)),sum(map$all)==length(unique(id)))
 age<-as.numeric(sub("-year.*","",ifelse(grepl("^[0-9]+-year-old stage$",d),d,NA_character_)))
 sel<-which(source0=="H"&typ=="microglial cell"&is.finite(age)&age>=18)
 nm<-sort(unique(id[sel]),method="radix");ix<-sel[match(nm,id[sel])]
 for(v in list(age,sex,diag))stopifnot(all(v[sel]==v[ix][match(id[sel],nm)]))
 tab<-table(factor(id[sel],levels=nm),g[sel]);states<-colnames(tab)
 print(c(adults=length(nm),nuclei=length(sel)));print(colSums(tab))
 meta<-data.frame(donor=sprintf("H%03d",seq_along(nm)),age=age[ix],male=as.numeric(sex[ix]=="male"),
     dx=as.numeric(diag[ix]!="normal"),frac1=tab[,"Homeo"]/rowSums(tab),frac2=tab[,"Adapt"]/rowSums(tab),pmi=0,batches=0)
 stash(map,"HBCC_Banks")
 stash(data.frame(meta,nuclei=rowSums(tab),as.data.frame.matrix(tab)),"HBCC_flow")
 ensg<-readV(h,"raw/var/_index");symbol<-readV(h,"raw/var/feature_name")
 stopifnot(all(symbol[match(ids,ensg)]==genes))
 read0<-blk(h[["raw/X"]],length(ensg))
 set.seed(50301)
 donor<-match(id[sel],nm);halves<-ave(seq_along(sel),donor,FUN=function(a)sample(rep(1:2,length.out=length(a))))
 key<-paste(donor,g[sel],halves);groups<-unique(key);j<-match(key,groups);ig<-match(groups,key)
 k<-data.frame(donor=donor[ig],state=g[sel][ig],half=halves[ig],n=tabulate(j,nbins=length(groups)))
 y<-Matrix::sparseMatrix(i=integer(),j=integer(),x=numeric(),dims=c(length(ensg),nrow(k)))
 for(a in seq(1,length(id),by=2500)){
    b<-min(length(id),a+2499);v<-which(sel>=a&sel<=b);if(!length(v))next
    yy<-read0(a,b)[,sel[v]-a+1,drop=FALSE]
    y<-y+yy%*%sp(seq_along(v),j[v],c(length(v),nrow(k)))
    if(a%%25000==1)message("HBCC block ",a)
 }
 rownames(y)<-symbol
 makeHb<-function(ss){
    inc<-switch(ss,All=rep(TRUE,nrow(k)),HalfA=k$half==1,HalfB=k$half==2,k$state==ss)
    a<-which(inc);u<-sp(a,k$donor[a],c(nrow(k),nrow(meta)))
    n<-as.numeric(Matrix::crossprod(u,k$n));v<-y%*%u
    rowbind(lapply(if(ss=="All")c(10,20,50)else 20,function(m)collapse_nuclei(v,meta$donor,n,m,ss,meta)))
 }
 ans<-rowbind(lapply(c("All","HalfA","HalfB",states),makeHb))
 stash(ans,"HBCC")
}


# ----- 03  other -----

sunRun<-function(cp,dc,lk){
 s<-read.csv(dc);k<-read.csv(lk);y<-Matrix::Matrix(readRDS(cp)$state_counts,sparse=TRUE)
 k<-k[match(colnames(y),k$key),];i<-match(k$subject_id,s$subject_id)
 stopifnot(all(k$key==colnames(y)),!anyNA(i),!anyDuplicated(s$subject_id))
 meta<-data.frame(donor=sprintf("U%03d",seq_len(nrow(s))),age=s$age,male=as.numeric(s$sex=="Male"),
  dx=s$diagnosis,frac1=s$MG0/pmax(1,s$All),frac2=s$MG2/pmax(1,s$All),pmi=s$pmi,batches=s$n_batches)
 one<-function(st){
   a<-if(st=="All")seq_along(i) else which(k$state==st)
   u<-sp(a,i[a],c(ncol(y),nrow(s)))
   n<-as.numeric(Matrix::crossprod(u,k$nuclei))
   stopifnot(all(n==s[[st]]));v<-y%*%u
   rowbind(lapply(if(st=="All")c(10,20,50)else 20,function(m)collapse_nuclei(v,meta$donor,n,m,st,meta)))
 }
 ans<-rowbind(lapply(c("All",grep("^MG",names(s),value=TRUE)),one))
 stash(ans,"Sun")
 stash(data.frame(donor=meta$donor,s[,grep("^MG",names(s))]),"Sun_flow")
}
geoRun<-function(series,tar,soft){
 bulk<-series=="GSE146639"
 cc<-gzfile(soft,"rt");st<-readLines(cc,warn=FALSE);close(cc)
 ix<-which(startsWith(st,"^SAMPLE = "))
 get1<-function(z) vapply(seq_along(ix),function(i){
   b<-st[ix[i]:(c(ix[-1],length(st)+1)[i]-1)]
   u<-b[startsWith(b,z)]
   if(length(u)!=1)NA_character_ else substring(u,nchar(z)+1)
 },character(1))
 gsm<-get1("^SAMPLE = ");ttl<-get1("!Sample_title = ")
 nm<-utils::untar(tar,list=TRUE,tar="internal")
 nm<-grep(if(bulk)"featureCounts"else"[.]h5$",nm,value=TRUE)
 stopifnot(all(basename(nm)==nm),length(nm)==if(bulk)25 else 67)
 idx<-match(sub("_.*","",nm),gsm);stopifnot(!anyNA(idx),!anyDuplicated(idx))
 if(bulk){
    d<-get1("!Sample_characteristics_ch1 = donor id: ")[idx]
    ok<-get1("!Sample_characteristics_ch1 = passedpreprocessingqc: ")[idx]=="YES"
 }else{
    d<-sub(" .*","",ttl[idx]);ok<-!grepl(";",ttl[idx])
 }
 stopifnot(!anyNA(ok),!anyNA(d))
 key<-sort(unique(d[ok]),method="radix");di<-match(d,key)
 stash(data.frame(accession=gsm[idx],include=ok,donor=ifelse(ok,sprintf("D%02d",di),NA)),paste0(series,"_selection"))
 tmp<-tempfile();dir.create(tmp);on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
 utils::untar(tar,files=nm[ok],exdir=tmp,tar="internal")
 parse<-function(fn){
   if(bulk){
     co<-gzfile(fn,"rt");q<-read.delim(co,header=FALSE);close(co)
     val<-setNames(q[[2]],sub("[.].*","",q[[1]]));nb<-NA_real_
   }else{
     h<-hdf5r::H5File$new(fn,"r");on.exit(h$close_all());g<-h[["matrix"]]
     gene0<-g[["features/id"]][];genes0<-g[["features/name"]][]
     a<-g[["features/feature_type"]][]=="Gene Expression";sz<-as.integer(g[["shape"]][])
     x<-Matrix::sparseMatrix(i=as.integer(g[["indices"]][]),p=as.integer(g[["indptr"]][]),x=as.numeric(g[["data"]][]),index1=FALSE,dims=sz)
     val<-setNames(as.numeric(Matrix::rowSums(x)[a]),gene0[a]);nb<-sz[2]
     stopifnot(all(genes0[match(ids,gene0)]==genes))
   }
   stopifnot(all(ids%in%names(val)),!anyDuplicated(names(val)),all(val>=0))
   list(v=val,n=nb)
 }
 rr<-lapply(file.path(tmp,nm[ok]),parse)
 common<-Reduce(intersect,lapply(rr,function(a)names(a$v)))
 Y<-do.call(cbind,lapply(rr,function(a)a$v[common]))
 if(bulk){
   get2<-function(a)get1(paste0("!Sample_characteristics_ch1 = ",a,": "))[idx][ok]
   sm<-data.frame(donor=sprintf("D%02d",di[ok]),dx=get2("donor group"),age=as.numeric(get2("age")),
                  male=as.numeric(get2("gender")=="M"),region=get2("brain region"))
   stash(summarize_counts(Y,sm,ids),"NBB_regions")
 }
 counts<-t(rowsum(t(Y),di[ok],reorder=TRUE))
 m<-data.frame(donor=sprintf("D%02d",seq_along(key)),files=tabulate(di[ok]),features=length(common),
     cells=as.numeric(rowsum(matrix(vapply(rr,function(a)a$n,numeric(1))),di[ok],reorder=TRUE)))
 stash(summarize_counts(counts,m,ids),series)
}


# ----- 04  raw -----

# Optional verification against the large public files. Does not overwrite archived data.
raw_check<-function(){
 mode<-Sys.getenv("AD9_503_MODE","offline");stopifnot(mode%in%c("offline","download","full"))
 sunDir<-Sys.getenv("AD9_503_SUN","")
 if(mode=="offline"&&!nzchar(sunDir))return(invisible(NULL))
 dest<-Sys.getenv("AD9_503_RAW",file.path(proj,"Originals"))
 dir.create(dest,recursive=TRUE,showWarnings=FALSE)
 dest<-normalizePath(dest,winslash="/");mf<-read.csv(file.path(I,"Downloads.csv"))
 fp<-function(k)file.path(dest,k)
 oldto<-options(timeout=max(getOption("timeout"),10800));on.exit(options(oldto),add=TRUE)
 if(mode!="offline"){
  for(i in seq_len(nrow(mf))){
   path<-fp(mf$file[i]);if(!file.exists(path)){
     tmp<-paste0(path,".part")
     message("Downloading ",mf$file[i])
     code<-download.file(mf$url[i],tmp,mode="wb",method="libcurl",quiet=FALSE)
     stopifnot(code==0L)
     if(!endsWith(path,".json"))stopifnot(file.size(tmp)==mf$bytes[i],unname(tools::md5sum(tmp))==mf$md5[i])
     stopifnot(file.rename(tmp,path))
   }
   chk<-unname(tools::md5sum(path))==mf$md5[i]
   if(endsWith(path,".json")&&!chk)warning("Catalog metadata changed. Verify bank membership and asset version.")
   else if(!chk)stop("MD5 differs for ",path)
  }
 }
 if(mode=="download"&&!nzchar(sunDir))return(invisible(NULL))
 req<-c("Matrix","edgeR",if(mode=="full")c("hdf5r","jsonlite"))
 for(k in req)if(!requireNamespace(k,quietly=TRUE))stop("Install ",k," before the optional full run.")
 cache<-file.path(out,"Derived");dir.create(cache,showWarnings=FALSE)
 # Functions defined outside this local scope use a lexical binding to the cache in main().
 if(mode=="full"){
  asset<-jsonlite::fromJSON(fp("f6ea.json"),simplifyVector=FALSE)$datasets
  stopifnot(any(vapply(asset,function(x)x$dataset_version_id=="e1456d10-bc89-4d5e-aace-14a160f61d83",logical(1))))
  newHB(fp("ice.h5ad"),fp("84ce.json"))
  for(s in c("146639","204702"))geoRun(paste0("GSE",s),fp(paste0(s,".tar")),fp(paste0(s,".soft.gz")))
 }
 if(nzchar(sunDir)){
   find1<-function(n){
     w<-list.files(sunDir,recursive=TRUE,full.names=TRUE);w<-w[basename(w)==n]
     if(length(w)!=1L)stop("Need one exact match to ",n," below AD9_503_SUN")
     w
   }
   sunRun(find1("PFC_raw_5ef72c790751_281a4b7ad6c2.rds"),find1("PFC_donor_counts.csv"),find1("PFC_state_library_keys.csv"))
 }
 files<-list.files(cache,pattern="[.]csv$")
 ok<-vapply(files,function(k){
   read<-function(p)read.csv(file.path(p,k),check.names=FALSE,na.strings=c("","NA"))
   isTRUE(all.equal(read(cache),read(I),tolerance=1e-6))
 },logical(1))
 write.csv(data.frame(file=files,matched=ok),file.path(audit,"Derived_check.csv"),row.names=FALSE)
 if(!length(files)||!all(ok))stop("Derived data differ. See Derived_check.csv")
 writeLines(capture.output(sessionInfo()),file.path(audit,"Upstream_session.txt"))
}
cache<-file.path(out,"Derived")
raw_check()



# ----- 05  model -----

# Fixed primary tests and diagnostics. Library size and TMM are kept fixed under donor resampling.
rd<-function(n)read.csv(file.path(I,paste0(n,".csv")),check.names=FALSE,stringsAsFactors=FALSE)
put<-function(x,n,where=O)write.csv(x,file.path(where,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
pair<-c("AFMID","HAAO");genes<-c(pair,"NAMPT")
many<-function(x,f)rowbind(lapply(x,f))
RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(50321)
B<-2000L
ci<-function(z)as.numeric(quantile(z,c(.025,.975),na.rm=TRUE,names=FALSE))
norm0<-function(a,scaled=TRUE){
 l<-if(scaled)a$lib*a$tmm else a$lib
 for(g in genes)a[[g]]<-log2(1e6*(a[[paste0("count_",g)]]/l+2/mean(l))/(1+4/mean(l)))
 a
}
extract<-function(co,st="All",k=20,tmm=TRUE){
 a<-rd(co);a<-a[a$min_n==k&a$state==st,];stopifnot(!anyDuplicated(a$donor),all(a$n>=k))
 a$co<-co;a$depth<-log2(a$lib/a$n);a$yield<-log2(a$n)
 norm0(a,tmm)
}
mat<-function(a,mix=TRUE){
 co<-a$co[1]
 x<-cbind(one=1,age=a$age,male=a$male,depth=a$depth,yield=a$yield)
 if(co=="HBCC")x<-cbind(x,other=a$dx)
 if(co=="Sun")x<-cbind(x,early=1*(a$dx=="earlyAD"),late=1*(a$dx=="lateAD"),pmi=a$pmi,batches=a$batches)
 if(co=="MSSM")x<-cbind(x,AD=a$AD)
 if(co=="SEA")x<-cbind(x,pmi=a$pmi,model.matrix(~factor(group),a)[,-1,drop=FALSE])
 if(mix)x<-cbind(x,frac1=a$frac1,frac2=a$frac2)
 stopifnot(!anyNA(x));x
}
calc<-function(X,x,y){
 q<-qr(X);e<-qr.resid(q,cbind(rank(x),rank(y)))
 sum(e[,1]*e[,2])/sqrt(sum(e[,1]^2)*sum(e[,2]^2))
}
stats1<-function(X,x,y,boot=0){
 n<-length(x);df<-n-qr(X)$rank-1;stopifnot(length(y)==n,df>0,all(is.finite(c(x,y))))
 r<-calc(X,x,y)
 iv<-if(boot>0)ci(replicate(boot,{i<-sample.int(n,replace=TRUE);calc(X[i,,drop=FALSE],x[i],y[i])}))else rep(NA_real_,2)
 data.frame(n=n,raw=cor(x,y,method="spearman"),r=r,lo=iv[1],hi=iv[2],df=df,p=2*pt(-abs(r)*sqrt(df/(1-r*r)),df))
}
# Compare with a permutation of the second rank residual, with covariates projected again.
perm<-function(X,x,y,nperm=4999){
 Q<-qr(X);e<-qr.resid(Q,cbind(rank(x),rank(y)))
 obs<-abs(cor(e)[1,2])
 (1+sum(replicate(nperm,abs(cor(e[,1],qr.resid(Q,sample(e[,2]))))>=obs)))/(nperm+1)
}
coh<-c("HBCC","Sun")
primary<-many(pair,function(g)many(coh,function(co){
 a<-extract(co);X<-mat(a);x<-a[[g]];y<-a$NAMPT
 cbind(data.frame(cohort=co,gene=g,cells=sum(a$n),age_min=min(a$age),age_med=median(a$age),age_max=max(a$age),
                   detected=sum(a[[paste0("count_",g)]]>0),det_NAMPT=sum(a$count_NAMPT>0)),
       stats1(X,x,y,B),permutation=perm(X,x,y))
}))
primary$Holm2<-ave(primary$p,primary$gene,FUN=function(v)p.adjust(v,"holm"))
primary$permHolm2<-ave(primary$permutation,primary$gene,FUN=function(v)p.adjust(v,"holm"))
put(primary,"01_Main");print(primary)
points0<-many(coh,function(co){
 a<-extract(co)
 e<-scale(qr.resid(qr(mat(a)),sapply(a[genes],rank)))
 data.frame(cohort=co,a[,c("donor","dx","age","n","frac1","frac2")],e)
})
put(points0,"02_Residuals")
sens<-many(pair,function(g)many(coh,function(co){
 ways<-c("TMM20","TMM10","TMM50","Raw20","NoMix","Control",if(co=="HBCC")c("A_to_B","B_to_A"))
 many(ways,function(w){
 k<-switch(w,TMM10=10,TMM50=50,20)
 a<-extract(co,k=k,tmm=w!="Raw20")
 if(w=="Control")a<-if(co=="Sun")a[a$dx=="nonAD",] else a[a$dx==0,]
 X<-mat(a,w!="NoMix");x<-a[[g]];y<-a$NAMPT
 if(w%in%c("A_to_B","B_to_A")){
   u<-extract(co,"HalfA");v<-extract(co,"HalfB")
   common<-intersect(u$donor,v$donor);u<-u[match(common,u$donor),];v<-v[match(common,v$donor),]
   X<-cbind(mat(u),depthB=v$depth,yieldB=v$yield)
   if(w=="A_to_B"){x<-u[[g]];y<-v$NAMPT}else{x<-v[[g]];y<-u$NAMPT}
 }
 cbind(data.frame(cohort=co,gene=g,test=w),stats1(X,x,y,if(w%in%c("A_to_B","B_to_A"))B else 0))
 })
}))
put(sens,"03_Sensitivity")
geo<-many(c("GSE146639","GSE204702"),function(s){
 a<-norm0(rd(s));stopifnot(!anyDuplicated(a$donor))
 many(pair,function(g)cbind(data.frame(series=s,gene=g,files=sum(a$files),cells=if(all(is.na(a$cells)))NA else sum(a$cells)),
  stats1(matrix(1,nrow(a),1),a[[g]],a$NAMPT,B)))
})
geo$q4<-p.adjust(geo$p,"BH");put(geo,"04_GEO")
des<-many(coh,function(co){
 a<-rd(co);sts<-if(co=="HBCC")c("All","Homeo","Adapt","ADAM","Prolif","exAM")else c("All",paste0("MG",c(0:8,10:12)))
 many(sts,function(st){
   b<-a[a$min_n==20&a$state==st,];nn<-nrow(b)
   many(pair,function(g){
    val<-if(nn>=30){z<-extract(co,st);calc(mat(z,st=="All"),z[[g]],z$NAMPT)}else NA_real_
    data.frame(cohort=co,state=st,gene=g,n=nn,nuclei=sum(b$n),detected=sum(b[[paste0("count_",g)]]>0),
               det_NAMPT=sum(b$count_NAMPT>0),median_count=median(b[[paste0("count_",g)]]),descriptive_r=val)
   })
 })
})
put(des,"05_Coverage")
ref<-subset(rd("20_Posthoc_composition"),gene%in%pair&method=="TMM")
put(ref,"06_Prior")



# ----- 06  prior -----

uniq<-function(x)length(unique(x))
key<-function(x)paste(x$donor,x$region,x$assay)
bucket<-function(x)paste(x$region,x$assay,sep="_")
scs<-c("SEA","MSSM_clean","MSSM_65")
areas<-c("MEC","DFC","MTG")
gate0<-rd("05_Paired_gate");E<-rd("04_Expression_by_state")
s<-rd("S_libraries");s$older<-NA
m<-rbind(s,rd("P_libraries"))
fac<-rbind(rd("S_factors"),rd("P_factors"))
fac<-fac[fac$scope%in%scs,]
stopifnot(!anyDuplicated(m$id),!anyDuplicated(fac[c("scope","min_n","id")]),all(fac$id%in%m$id))
ms<-rd("SEA_metadata");mp<-rd("MSSM_metadata")
mp$region<-"DLPFC";mp$pmi<-mp$ab_pct<-mp$tau_pct<-NA_real_
meta<-rbind(ms,mp);stopifnot(!anyDuplicated(meta[c("donor","region")]))
d<-m[match(fac$id,m$id),]
idx<-match(paste(d$donor,d$region),paste(meta$donor,meta$region))
stopifnot(!anyNA(idx))
d<-cbind(fac[,c("scope","min_n","tmm")],d,meta[idx,c("age","sex","pmi","ab_pct","tau_pct")])
d$male<-as.numeric(d$sex=="male");d$AD<-ifelse(d$scope=="SEA",NA_real_,as.numeric(d$group=="AD_only"))
d$cell<-bucket(d);d$L<-d$lib*d$tmm
stopifnot(all(d$L>0),all(d$n>=d$min_n),all(d$sex%in%c("male","female")),!anyNA(d$age),
          all(with(subset(d,scope=="SEA"),ab==is.finite(ab_pct)&tau==is.finite(tau_pct))),
          all(with(subset(d,scope!="SEA"),older==(age>=65))))
addmix<-function(z){
 a<-m[m$state=="All",];i<-match(key(z),key(a))
 for(s0 in c("MG0","MG2")){
   v<-m[m$state==s0,];n<-v$n[match(key(z),key(v))];n[is.na(n)]<-0
   z[[s0]]<-n/a$n[i]
 }
 stopifnot(!anyNA(z$MG2),all(z$MG2+z$MG0<1.000001))
 z
}
# SEA: rank inside each assay/region, average ranks across assays then regions for each donor.
# Match all-state comparisons to the two genes' common eligible strata.
seaRank<-function(z,g){
 em<-subset(E,scope=="SEA"&min_n==20&state=="All"&pass&n>=10)
 z<-z[z$cell%in%intersect(bucket(em[em$gene==g,]),bucket(em[em$gene=="NAMPT",])),]
 for(k in c(g,"NAMPT","depth","yield","MG0","MG2")){
   z[[k]]<-ave(z[[k]],z$cell,FUN=function(x)(rank(x)-.5)/length(x))
 }
 cols<-c(g,"NAMPT","depth","yield","MG0","MG2")
 y<-aggregate(z[cols],z[c("donor","region")],mean)
 w<-aggregate(y[cols],y["donor"],mean)
 cbind(w,z[match(w$donor,z$donor),c("age","male","pmi","group")])
}


# ----- 07  states -----

# Re-create previous donor libraries. Never use a regional row as a person.
oldData<-function(sc,st="All"){
 a<-d[d$scope==sc&d$min_n==20&d$state==st,]
 a$co<-if(sc=="SEA")"SEA"else"MSSM";a$depth<-log2(a$lib/a$n);a$yield<-log2(a$n)
 for(g in genes)a[[paste0("count_",g)]]<-a[[paste0("umi_",g)]]
 a<-many(sort(unique(a$cell),method="radix"),function(q)norm0(a[a$cell==q,]))
 if(st=="All"){a<-addmix(a);a$frac1<-a$MG0;a$frac2<-a$MG2}
 a[order(a$donor,a$cell,method="radix"),]
}
se<-oldData("SEA");ms0<-oldData("MSSM_clean")
stopifnot(nrow(se)==596,nrow(ms0)==596,uniq(se$donor)==84,uniq(ms0$donor)==596)
for(g in pair){
 r0<-seaRank(se,g);r0$co<-"SEA";r0$frac1<-r0$MG0;r0$frac2<-r0$MG2
 for(z in list(r0,ms0)){
  stopifnot(abs(calc(mat(z),z[[g]],z$NAMPT)-ref$partial_r[ref$gene==g & ref$set==z$co[1]])<1e-8)
 }
}
sunGate<-subset(rd("Sun_gate"),min_nuclei==20&scope!="All")
# Effects are r(B)-r(A) in precisely matched donors. Paired bootstrap retains both states.
stateTest<-function(a,b,lab,g,priorOK=TRUE){
 ids0<-sort(intersect(a$donor,b$donor),method="radix")
 u<-a[match(ids0,a$donor),];v<-b[match(ids0,b$donor),]
 n<-length(ids0);stopifnot(n>=30,!anyDuplicated(a$donor),!anyDuplicated(b$donor))
 X<-mat(u,FALSE);Y<-mat(v,FALSE)
 det<-function(a,g)sum(a[[paste0("count_",g)]]>0)
 dets<-c(det(u,g),det(v,g),det(u,"NAMPT"),det(v,"NAMPT"))
 test<-priorOK&&min(dets)>=.70*n
 cr<-function(i)c(calc(X[i,,drop=FALSE],u[[g]][i],u$NAMPT[i]),
                   calc(Y[i,,drop=FALSE],v[[g]][i],v$NAMPT[i]))
 r<-cr(seq_len(n));db<-diff(r)
 iv<-c(NA,NA);p0<-NA;se0<-NA_real_
 if(test){
   bb<-replicate(B,diff(cr(sample.int(n,replace=TRUE))))
   stopifnot(all(is.finite(bb)));iv<-ci(bb);se0<-sd(bb);p0<-2*pnorm(-abs(db)/se0)
 }
 data.frame(cohort=lab,gene=g,A=u$state[1],B=v$state[1],n=n,det_A=dets[1],det_B=dets[2],NAMPT_A=dets[3],
   NAMPT_B=dets[4],prior_pass=priorOK,tested=test,r_A=r[1],r_B=r[2],delta=db,lo=iv[1],hi=iv[2],boot_se=se0,p=p0)
}
ss<-many(pair,function(g){
 h<-stateTest(extract("HBCC","Homeo"),extract("HBCC","Adapt"),"HBCC",g)
 r<-stateTest(extract("Sun","MG0"),extract("Sun","MG2"),"Sun",g,all(sunGate$pass[sunGate$gene%in%c(g,"NAMPT")]))
 x<-many(c("SEA","MSSM_clean"),function(sc){
  a<-oldData(sc,"MG0");b<-oldData(sc,"MG2")
  ids2<-sort(names(which(table(a$cell)>=30)),method="radix")
  many(ids2,function(c0){
    gt<-gate0[gate0$scope==sc&gate0$min_n==20&bucket(gate0)==c0&gate0$gene%in%c("NAMPT",g),]
    stopifnot(nrow(gt)==2)
    lab<-if(sc=="SEA")paste0("SEA-",gt$region[1])else "MSSM"
    stateTest(a[a$cell==c0,],b[b$cell==c0,],lab,g,all(gt$pass))
  })
 })
 rbind(h,r,x)
})
ss$q<-NA_real_;ss$q[ss$tested]<-p.adjust(ss$p[ss$tested],"BH")
put(ss,"07_State_pairs")
# Diagnostic stricter count screen, reported separately for the new HBCC pair.
strict<-many(genes,function(g){
 a<-extract("HBCC","Homeo");b<-extract("HBCC","Adapt");id0<-intersect(a$donor,b$donor)
 many(list(a,b),function(u){
   z<-u[u$donor%in%id0,];sm<-min(table(z$dx));req<-ceiling(if(sm>10)10+.7*(sm-10)-1e-12 else sm)
   l<-z$lib*z$tmm;y<-z[[paste0("count_",g)]];k<-sum(y/l>=10/median(l))
   data.frame(gene=g,state=z$state[1],n=nrow(z),required=req,above=k,pass=k>=req&sum(y)>=15)
 })
})
put(strict,"08_HBCC_strict_gate")
# Modifier tests are regressions on standardized ranks, not differences of correlations.
# Use HC3 for independent donors. SEA-AD has repeated donor observations (CR1).
interact0<-function(z,w,lab,term,loc=FALSE){
 co<-z$co[1];sea<-co=="SEA"
 center<-function(x)as.numeric(scale(rank(x)))
 X<-mat(z);w0<-w
 if(sea){
   center<-function(x)ave(x,z$cell,FUN=function(a)as.numeric(scale(rank(a))))
   X<-cbind(X,model.matrix(~factor(cell),z)[,-1,drop=FALSE])
 }
 x<-center(z$AFMID);y<-center(z$NAMPT)
 if(loc){w0<-center(w);X<-cbind(X,local=w0)}
 if(term=="Age")w0<-(w-mean(w))/10
 X<-cbind(X,main=x)
 if(co=="Sun"&&term=="AD")X<-cbind(X,earlyx=x*(z$dx=="earlyAD"))
 q<-qr(X);X<-cbind(X[,q$pivot[seq_len(q$rank)],drop=FALSE],tested=x*w0)
 n<-nrow(X);k<-ncol(X);m<-uniq(z$donor)
 fit<-lm.fit(X,y);stopifnot(k==fit$rank,!anyNA(fit$coefficients))
 inv<-solve(crossprod(X));e<-fit$residuals
 if(sea){
   u<-rowsum(X*e,z$donor);V<-inv%*%crossprod(u)%*%inv*(m/(m-1))*((n-1)/(n-k));df<-m-1
 }else{
   h<-rowSums((X%*%inv)*X)
   u<-X*as.numeric(e/(1-h));V<-inv%*%crossprod(u)%*%inv;df<-n-k
 }
 b<-as.numeric(fit$coefficients[k]);s<-sqrt(V[k,k]);a<-qt(.975,df)*s
 data.frame(cohort=lab,modifier=term,donors=m,rows=n,df=df,beta=b,se=s,lo=b-a,hi=b+a,p=2*pt(-abs(b/s),df))
}
ee<-subset(E,scope=="SEA"&min_n==20&state=="All"&pass&n>=10)
zse<-se[se$cell%in%intersect(bucket(ee[ee$gene=="AFMID",]),bucket(ee[ee$gene=="NAMPT",])),]
sun0<-extract("Sun");hb<-extract("HBCC")
inter<-rbind(many(list(hb,sun0,ms0,zse),function(z)interact0(z,z$age,z$co[1],"Age")),
             interact0(sun0,1*(sun0$dx=="lateAD"),"Sun","AD"),interact0(ms0,ms0$AD,"MSSM","AD"),
             many(c("ab_pct","tau_pct"),function(v){
               u<-zse[is.finite(zse[[v]]),]
               u<-u[ave(u[[v]],u$cell,FUN=function(x)length(x)>=10&&sd(x)>0)>0,]
               interact0(u,u[[v]],"SEA",if(v=="ab_pct")"6E10"else"AT8",TRUE)
             }))
inter$q8<-p.adjust(inter$p,"BH");put(inter,"09_Modifiers")
# Post hoc sensitivity analyses requested by the discrepancy between datasets.
steps<-many(coh,function(co){
 a<-extract(co);X<-mat(a)
 many(pair,function(g)many(c("Raw","Demographic","Technical","Composition"),function(k){
  keep<-switch(k,Raw="one",Demographic=setdiff(colnames(X),c("depth","yield","frac1","frac2","batches")),
      Technical=setdiff(colnames(X),c("frac1","frac2")),Composition=colnames(X))
  fit<-stats1(X[,keep,drop=FALSE],a[[g]],a$NAMPT)
  data.frame(cohort=co,gene=g,model=k,n=fit$n,r=fit$r)
 }))
})
put(steps,"10_Adjustments")
# NBB sample-level detail: controls for region mix, leave-one-out, and both regions separately.
nb<-norm0(rd("NBB_regions"));allnb<-norm0(rd("GSE146639"))
meta0<-unique(nb[c("donor","age","male","dx")]);stopifnot(nrow(meta0)==nrow(allnb))
allnb<-merge(allnb,meta0,by="donor",sort=FALSE)
allnb$fG<-as.numeric(tapply(nb$region=="GFS",nb$donor,mean)[allnb$donor])
nbout<-many(pair,function(g)many(c("Adjusted","GFS","LPS"),function(k){
 u<-if(k=="Adjusted")allnb else nb[nb$region==k,]
 X<-if(k=="Adjusted")model.matrix(~age+male+factor(dx)+fG,u) else matrix(1,nrow(u),1)
 x<-u[[g]];y<-u$NAMPT
 loo<-vapply(seq_along(x),function(i)calc(X[-i,,drop=FALSE],x[-i],y[-i]),numeric(1))
 cbind(data.frame(gene=g,test=k,loo_min=min(loo),loo_max=max(loo)),stats1(X,x,y))
}))
nbout$q6<-p.adjust(nbout$p,"BH");put(nbout,"11_NBB_checks")
# Diagnostic per-cohort estimates, never compared by subtracting their P values.
dxout<-many(list(hb,sun0,ms0),function(a){
 many(sort(unique(if(a$co[1]=="MSSM")a$group else a$dx),method="radix"),function(k){
   dx<-if(a$co[1]=="MSSM")a$group else a$dx;z<-a[dx==k,]
   cbind(data.frame(cohort=z$co[1],subgroup=k),stats1(mat(z),z$AFMID,z$NAMPT))
 })
})
put(dxout,"12_Diagnosis")



# ----- 08  extra -----

# Post hoc composition and cross-cohort sensitivity. Do not interpret a cohort difference as an age effect.
extra<-many(coh,function(co){
 z<-extract(co);a<-rd(paste0(co,"_flow"))
 fields<-if(co=="HBCC")c("Homeo","Adapt","ADAM","Prolif","exAM")else grep("^MG",names(a),value=TRUE)
 p<-as.matrix(a[match(z$donor,a$donor),fields]);stopifnot(all(rowSums(p)==z$n))
 p<-p/z$n
 many(pair,function(g)many(c("AllStates","OtherGene","Age65"),function(test){
  keep<-if(test=="Age65")z$age>=65 else rep(TRUE,nrow(z))
  u<-z[keep,];X<-switch(test,AllStates=cbind(mat(u,FALSE),p[keep,-1,drop=FALSE]),
                 OtherGene=cbind(mat(u),rank(u[[setdiff(pair,g)]])),Age65=mat(u))
  cbind(data.frame(cohort=co,gene=g,test=test),stats1(X,u[[g]],u$NAMPT))
 }))
})
put(extra,"13_Additional_checks")
gap<-many(pair,function(g){
 bootR<-function(a){
    X<-mat(a);x<-a[[g]];y<-a$NAMPT;n<-nrow(a)
    replicate(B,{j<-sample.int(n,replace=TRUE);calc(X[j,,drop=FALSE],x[j],y[j])})
 }
 db<-bootR(sun0)-bootR(hb);iv<-ci(db)
 data.frame(gene=g,contrast="Sun_minus_HBCC",difference=diff(primary$r[primary$gene==g]),lo=iv[1],hi=iv[2])
})
put(gap,"14_Cohort_gap")
# Minimum expression check on all-state libraries under the previous count rule.
qc<-many(coh,function(co){
 a<-extract(co);L<-a$tmm*a$lib;sm<-min(table(a$dx));req<-ceiling(if(sm>10)10+.7*(sm-10)-1e-12 else sm)
 many(genes,function(g){
   y<-a[[paste0("count_",g)]];above<-sum(y/L>=10/median(L))
   data.frame(cohort=co,gene=g,n=length(L),total=sum(y),required=req,above=above,pass=above>=req&sum(y)>=15)
 })
})
put(qc,"15_Overall_count_gate")
writeLines(capture.output(sessionInfo()),file.path(audit,"R_session.txt"))



# ----- 09  split -----

# Reliability of each target in the one fixed random split, a diagnostic only.
u1<-extract("HBCC","HalfA");v1<-extract("HBCC","HalfB");both<-intersect(u1$donor,v1$donor)
u1<-u1[match(both,u1$donor),];v1<-v1[match(both,v1$donor),]
XX<-cbind(mat(u1),depthB=v1$depth,yieldB=v1$yield)
rel<-many(genes,function(g)cbind(data.frame(gene=g),stats1(XX,u1[[g]],v1[[g]],B)))
put(rel,"16_Split_reliability")
z<-sun0;f<-rd("Sun_flow");f<-f[match(z$donor,f$donor),];frac<-as.matrix(f[,-1])/z$n
fsets<-list(Baseline=c("MG0","MG2"),NonMarker=setdiff(colnames(frac),c("MG5","MG6","MG7","MG10")),
            MarkerPlus=c("MG0","MG2","MG5","MG6","MG7","MG10"),AllStates=colnames(frac)[-1])
mx<-many(pair,function(g)many(names(fsets),function(k){
  X<-cbind(mat(z,FALSE),frac[,fsets[[k]],drop=FALSE])
  cbind(data.frame(gene=g,model=k),stats1(X,z[[g]],z$NAMPT))
}))
put(mx,"17_Sun_composition")



# ----- 10  plot -----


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


# ----- 11  f1 -----

rot<-function(x,y,s)grid::grid.text(s,x/100,y/100,rot=90,gp=grid::gpar(col=muted,fontsize=10.7,fontface=2))
cc<-c(blue,teal);fade<-function(c,p)grDevices::adjustcolor(c,alpha.f=p)
hline<-function(y)ln(1,y,99,y,"#C8D8DD",1.15)
tile<-function(x,y,w,h,r,width=.7){
 boxg(x,y,w,h,dive(r,width))
 tx(x,y,fmt(r,2),10.9,if(abs(r)>.64*width)"white"else ink,.5,2)
}
fig1<-function(){
 for(i in 1:2){
   z<-points0[points0$cohort==coh[i],];off<-(i-1)*50.2;col<-cc[i]
   mark(off+1,97.9,letters[i],c("HBCC  /  adult microglia","Sun  /  older microglia")[i])
   tx(off+48.5,97.9,paste0(nrow(z)," donors"),11,col,1,2)
   tx(off+25.6,94.2,sprintf("Adjusted r = %+.3f     95%% CI  [%+.3f, %+.3f]",primary$r[i],primary$lo[i],primary$hi[i]),11.7,col,.5,2)
   fx<-xx(off+7.4,off+44.3,-2.55,2.55);fy<-xx(69.5,88.2,-3.3,3.3)
   for(k in -2:2){
     ln(fx(k),fy(-3.3),fx(k),fy(3.3),if(k==0)"#94A8B2"else faint,.85,if(k==0)2 else 1)
     tx(fx(k),68,k,10,muted)
   }
   for(k in -3:3){
     ln(fx(-2.55),fy(k),fx(2.55),fy(k),if(k==0)"#94A8B2"else faint,.85,if(k==0)2 else 1)
     tx(off+6.2,fy(k),k,10,muted,1)
   }
   rot(off+2.2,78.7,"NAMPT residual (SD)")
   tx(fx(0),65.5,"AFMID rank residual (SD)",11,muted,.5,2)
   pt(fx(z$AFMID),fy(z$NAMPT),fade(col,.54),.82)
   q<-range(z$AFMID);curve1(fx(q),fy(q*primary$r[i]),rust,2.1)
   hist0<-hist(z$AFMID,breaks=seq(-2.55,2.55,length.out=31),plot=FALSE)
   hist1<-hist(z$NAMPT,breaks=seq(-3.3,3.3,length.out=31),plot=FALSE)
   w<-hist0$counts/max(hist0$counts)*3.3
   boxg(fx(hist0$mids),88.8+w/2,1.12,w,fade(col,.73))
   w<-hist1$counts/max(hist1$counts)*3.3
   boxg(off+44.9+w/2,fy(hist1$mids),w,.545,fade(col,.73))
 }
 hline(63.5);ln(50,64.5,50,98)
 mark(1,61,"c","Effect of covariate adjustment")
 for(i in 1:2){dot(12+18*(i-1),57.3,cc[i],1.25);tx(14+18*(i-1),57.3,coh[i],10.8,cc[i],0,2)}
 fx<-c(8.8,18.5,28,38);fy<-xx(37.7,54.6,-.43,.5)
 for(k in (-2:2)*.2){
   ln(6.7,fy(k),42.2,fy(k),if(k==0)muted else faint,1,if(k==0)2 else 1)
   tx(5.7,fy(k),sprintf("%.1f",k),10,muted,1)
 }
 for(g in pair)for(i in 1:2){
   z<-steps[steps$gene==g&steps$cohort==coh[i],];y<-fy(z$r)
   ln(fx[1:3],y[1:3],fx[2:4],y[2:4],cc[i],1.9,if(g=="AFMID")1 else 2)
   pt(fx,y,cc[i],1.14,if(g=="AFMID")16 else 18)
   tx(48.4,tail(y,1)+if(g=="HAAO"&&i==1).25 else if(i==2)-.15 else .18,fmt(tail(z$r,1)),10.2,cc[i],1,2)
 }
 tx(fx,35.7,c("Raw","Clinical","+ QC","+ Mix"),10,muted,.5,2)
 pt(6.7,32.6,ink,1.15);tx(8.4,32.6,"AFMID",10.8,ink,0,4)
 pt(18.4,32.6,ink,1.15,18);tx(20.1,32.6,"HAAO",10.8,ink,0,4)
 tx(48.3,32.6,"Correlation with NAMPT",10.5,muted,1)
 ln(50,32,50,62)
 mark(51.6,61,"d","Split-nucleus check in HBCC")
 tx(51.8,57.2,"Disjoint halves within 194 donors",11,muted,0)
 ev<-rbind(rel[,c("r","lo","hi")],subset(sens,cohort=="HBCC"&gene=="AFMID"&test%in%c("A_to_B","B_to_A"))[,c("r","lo","hi")])
 fx<-xx(71.5,91.1,-.22,.55)
 for(k in c(-.2,0,.2,.4)){ln(fx(k),36,fx(k),55,if(k==0)muted else faint,1,if(k==0)2 else 1);tx(fx(k),34.3,sprintf("%.1f",k),10,muted)}
 for(i in 1:5){
   y<-52.9-3.96*(i-1);co<-if(i<=3)blue else rust
   tx(51.8,y,c("AFMID A / B","HAAO A / B","NAMPT A / B","AFMID A / N B","AFMID B / N A")[i],10.4,co,0,2)
   ln(fx(ev$lo[i]),y,fx(ev$hi[i]),y,co,2.3);dot(fx(ev$r[i]),y,co,1.17)
   tx(98.6,y,fmt(ev$r[i]),10.3,co,1,2)
 }
 tx(75,31.9,"N = NAMPT     |     Adjusted r and 95% CI",10.3,muted)
 hline(30)
 mark(1,27.7,"e","Cross-platform comparisons")
 tx(1.3,24,"Donor-level Spearman correlations with NAMPT",10.6,muted,0)
 tx(1.3,20.5,"Source",10.5,ink,0,2);tx(21,20.5,"n",10.5,ink,.5,2);tx(c(30.7,42.6),20.5,pair,11,ink,.5,4)
 for(i in 1:2){
  y<-16.8-(i-1)*6.8;z<-geo[geo$series==unique(geo$series)[i],]
  tx(1.35,y,z$series[1],10.8,ink,0,2);tx(21,y,z$n[1],10.8,ink,.5,2)
  tx(1.35,y-2.6,c("Sorted bulk","CD45+ cells")[i],10,muted,0)
  for(j in 1:2){
    x<-c(30.7,42.6)[j];tile(x,y,11.2,3.7,z$r[j],.85)
    tx(x,y-3.3,paste0("q ",pp(z$q4[j])),9.9,muted)
  }
 }
 tx(1.35,2.7,"Mixed cell populations limit direct comparison.",10.4,muted,0)
 ln(50,2,50,29)
 mark(51.6,27.7,"f","AFMID expression coverage")
 tx(51.8,24,"Donors clearing the count threshold",10.8,muted,0)
 z<-subset(qc,gene=="AFMID")
 for(i in 1:2){
   y<-18.4-(i-1)*6.5
   tx(51.8,y,coh[i],11.2,cc[i],0,2)
   w<-z$above[i]/z$n[i]*26;u<-63+z$required[i]/z$n[i]*26
   boxg(76,y,26,2.5,faint);boxg(63+w/2,y,w,2.5,cc[i]);ln(u,y-1.8,u,y+1.8,ink,2.6)
   tx(98.7,y,paste(z$above[i],z$n[i],sep="/"),10.6,cc[i],1,2)
 }
 ln(52.4,5.1,52.4,7.4,ink,2.6);tx(54.1,6.25,"Required count",10.2,muted,0)
 tx(51.8,2.7,"HBCC requires 66 donors and Sun requires 47.",10.2,muted,0)
}
figOut(Figs,"Figure_1_Replication",fig1)



# ----- 12  f2 -----

fig2<-function(){
 mark(1,97.9,"a","State comparisons within the same donors")
 tx(98.5,97.9,"Adjusted correlations with NAMPT",11,muted,1)
 tx(1.1,94.4,"HBCC compares Homeo with Adapt. The other cohorts compare MG0 with MG2.",11,muted,0)
 ln(1,92.3,99,92.3)
 for(j in 1:2){
   off<-if(j==1)21 else 60.5
   z<-ss[ss$gene==pair[j],];z<-z[match(c("HBCC","SEA-DFC","SEA-MEC","SEA-MTG","MSSM","Sun"),z$cohort),]
   tx(off+18.5,90.2,pair[j],13,if(j==1)rust else teal,.5,4)
   tx(off+c(4.4,13.4,23.8,34.0),86.8,c("A","B","B - A","BH q"),10.7,ink,.5,2)
   if(j==1){tx(1.2,86.8,"Cohort",10.7,ink,0,2);tx(17.3,86.8,"Pairs",10.7,ink,.5,2)}
   for(i in 1:nrow(z)){
     y<-82.8-4.05*(i-1)
     if(j==1){
       if(i%%2==1)boxg(50,y,98,3.85,paper)
       tx(1.2,y,z$cohort[i],11.1,ink,0,2);tx(17.3,y,z$n[i],11,muted)
     }
     tile(off+4.4,y,8.65,3.65,z$r_A[i],.57);tile(off+13.4,y,8.65,3.65,z$r_B[i],.57)
     tx(off+23.8,y,fmt(z$delta[i]),10.6,if(z$tested[i])ink else muted,.5,if(z$tested[i])2 else 1)
     tx(off+34,y,if(z$tested[i])pp(z$q[i]) else "Low",10.7,if(z$tested[i])ink else "#90602A",.5,if(z$tested[i])1 else 2)
   }
 }
 ln(60.05,60.7,60.05,91.4,"#BDCED4",.95)
 tx(1.2,58.7,"Low = expression gate failed. HBCC passed the detection rule only.",10.4,muted,0)
 for(i in 1:41)boxg(76+i*.418,58.7,.45,1.37,dive((i-21)*.0285,.57))
 tx(c(74,95.8),58.7,c("-0.57","+0.57"),9.8,muted)
 hline(56.3)
 mark(1,53.6,"b","Differences between states")
 tx(1.2,50.1,"Paired bootstrap 95% intervals",10.8,muted,0)
 fx<-xx(14.2,48,-1.2,1.2)
 for(k in seq(-1,1,.5)){
    ln(fx(k),23.7,fx(k),48.2,if(k==0)muted else faint,1,if(k==0)2 else 1)
    tx(fx(k),22.2,sprintf("%.1f",k),10,muted)
 }
 t<-ss[ss$tested,];t<-t[c(1:3,4:nrow(t)),]
 for(i in 1:nrow(t)){
   y<-46.2-(i-1)*3.38-ifelse(i>3,1.25,0);col<-if(t$gene[i]=="AFMID")rust else teal
   tx(1.2,y,t$cohort[i],10.3,col,0,2)
   ln(fx(t$lo[i]),y,fx(t$hi[i]),y,col,2.3)
   pt(fx(t$delta[i]),y,col,1.32,if(i<=3)16 else 18)
 }
 ln(1,37.18,48.5,37.18);pt(5,19.2,rust,1.25);tx(6.5,19.2,"AFMID",10.6,rust,0,4)
 pt(17.5,19.2,teal,1.25,18);tx(19,19.2,"HAAO",10.6,teal,0,4);tx(48,19.2,"Difference in r  (B - A)",10.4,muted,1)
 ln(50,18.4,50,55)
 mark(51.5,53.6,"c","AFMID interaction tests")
 tx(51.7,50.1,"Modifier",10.8,muted,0,2);tx(81.6,50.1,"Coefficient",10.8,muted,.5,2);tx(98.6,50.1,"BH q",10.8,muted,1,2)
 fx<-xx(72.5,90.9,-.30,.30)
 for(k in c(-.3,0,.3)){
   ln(fx(k),22.1,fx(k),48.1,if(k==0)muted else faint,1,if(k==0)2 else 1)
   tx(fx(k),20.5,sprintf("%.1f",k),10,muted)
 }
 for(i in seq_len(nrow(inter))){
   y<-46.5-3.25*(i-1);co<-if(i<=4)blue else if(i<=6)purple else teal
   tx(51.8,y,paste(inter$cohort[i],inter$modifier[i],sep="  /  "),10.3,co,0,2)
   ln(fx(inter$lo[i]),y,fx(inter$hi[i]),y,co,1.7)
   pt(fx(inter$beta[i]),y,co,1.1,15)
   tx(98.5,y,pp(inter$q8[i]),10.3,ink,1)
 }
 hline(17.2)
 mark(1,14.6,"d","Sensitivity to state composition in Sun")
 tx(98.5,14.6,"378 donors",10.8,teal,1,2)
 tx(c(29,48,67,86),11,c("MG0 + MG2","Non-marker states","Plus four states","All states"),10.4,muted,.5,2)
 for(i in 1:2){
    y<-7.3-(i-1)*4.05
    tx(1.4,y,pair[i],11.3,if(i==1)rust else teal,0,4)
    z<-mx[mx$gene==pair[i],]
    for(k in 1:4)tile(10+19*k,y,18.45,3.62,z$r[k],.36)
 }
}
figOut(Figs,"Figure_2_States",fig2)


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
 stopifnot(length(ids)==17,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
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
 stopifnot(all(file.copy(file.path(Figs,c("Figure_1_Replication.png","Figure_2_States.png")),
                     file.path(medias,c("image1.png","image2.png")))))
 mem<-list.files(tmpd,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
 zip_files(file.path(out,"Report","AD9_Stage5_0_3_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_3_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_3_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 17 tables. Results written to ",out)
 invisible(out)
}
  main()
})
