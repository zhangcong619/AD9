# AD9  |  R source only  |  A06
# Local input directory: AD9_Stage5_0_6/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_6.zip
# Archive SHA-256: 812b81d9350b4032f45982ce416b586b6ca71ca0cedbcd87ee4721d4f51f8bb5
# Original R SHA-256: 6ea01051776ae9349cd69b853c5e00f30d995f24d98ba64df8b1af7f6fe7556b
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9  | Stage 5.0.6  |  HAAO in microglia across acute exposure and plaque microenvironments
# source("E:/AD9/Stage5_0_6_AD9.R", encoding="UTF-8")
# Standard R >= 4.3, with Cairo. Requires no network or R packages by default.
# Optional: set AD9_506_MODE=full for original GEO reconstruction, including the large xenograft matrix.
# This mode needs readxl and edgeR. AD9_506_RAW sets the download cache.
# AD9_506_MODE=external rebuilds all small sources plus barcode mapping, omitting the large count matrix.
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
 proj<-file.path(root,"AD9_Stage5_0_6")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="229173542577d2fc035c687e1af6a415")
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

extra<-list(Homeo=words("P2RY12 P2RY13 TMEM119 CX3CR1 SALL1 GPR34 FCRLS HEXB"),Glycolysis=words("SLC2A1 HK2 PFKFB3 ALDOA GAPDH PGK1 ENO1 PKM LDHA"),Acid=words("ATP6V1A ATP6V1B2 ATP6V1C1 ATP6V1D ATP6V0A1 ATP6V0C ATP6V0D1 ATP6AP1"),Protease=words("CTSB CTSD CTSL CTSS CTSZ LGMN"),IFN=words("ISG15 IFIT1 IFIT3 MX1 IRF7 RSAD2 STAT1 OAS1"))
sets<-c(panel[targets],extra)
key<-c("HAAO","AFMID","KMO","KYNU","QPRT","NAMPT","ACMSD","HIF1A","TFEB")
obsgenes<-unique(c(genes,unlist(extra,use.names=FALSE),key))
file1<-function(dir,pat){a<-list.files(dir,pat,full.names=TRUE);stopifnot(length(a)==1);a}


# ----- 02  fit -----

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


# ----- 03  raw -----

preprocess<-function(dir){
 f<-function(x)file.path(dir,x)
 one<-function(x)file1(dir,x)
 tab<-function(x)read.delim(one(x),check.names=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
 cs<-function(x)read.csv(one(x),check.names=FALSE,stringsAsFactors=FALSE)
 lines<-function(p){h<-gzfile(p,"rt");on.exit(close(h));readLines(h,warn=FALSE,encoding="UTF-8")}
 subg<-function(x,n){p<-paste0("!Sample_",n," = ");substring(x[startsWith(x,p)],nchar(p)+1L)}
 extract<-function(a,sym){
  # Gene symbols are compared case insensitively. A mouse alias is not silently substituted.
  nm<-toupper(sym);ix<-match(obsgenes,nm);ix[obsgenes%in%nm[duplicated(nm)]]<-NA_integer_
  out<-t(as.matrix(a)[ix,,drop=FALSE]);colnames(out)<-obsgenes;as.data.frame(out)
 }
 norm<-function(a,sym){
  a<-as.matrix(a);stopifnot(all(is.finite(a)),min(a)>=0,all(a==floor(a)))
  L<-colSums(a);tmm<-edgeR::calcNormFactors(a)
  cbind(data.frame(lib=L,tmm=tmm),extract(sweep(a,2,L*tmm,"/")*1e6,sym))
 }
 meta<-function(st,s,grp,age="all",sex="all",run="all",unit="TMM_CPM")data.frame(study=st,sample=s,group=grp,age=age,sex=sex,run=as.character(run),unit=unit)
 a<-tab("^GSE205803_");s<-names(a)[-1];title<-subg(lines(f("205803.soft.gz")),"title")
 ids<-sub(".*\\[(DH[0-9]+b)\\].*","\\1",title);t0<-title[match(s,ids)]
 stopifnot(length(ids)==16,!anyNA(t0),all(grepl("AB42[+-]",t0)),all(grepl("Young|Old",t0)))
 A<-cbind(meta("GSE205803",s,ifelse(grepl("AB42[+]",t0),"pos","neg"),ifelse(startsWith(t0,"Young"),"Young","Old"),unit="TPM"),lib=NA,tmm=NA,extract(a[-1],a[[1]]))
 keep0(data.frame(sample=s,title=t0,number=as.integer(sub(".*Microglia ([1-4]),.*","\\1",t0))),"Uptake_labels")
 b<-cs("^GSE165306_Bulk_counts");m<-cs("^GSE165306_Bulk_microglia")
 bx<-function(w){
  mm<-m[w,];s<-mm[[2]];stopifnot(all(s%in%names(b)),!anyDuplicated(s))
  cbind(meta("GSE165306",s,ifelse(mm$Genotype=="WT","WT",ifelse(mm$MeXO4=="+","pos","neg")),paste0("M",mm$Age),mm$Sex,mm$Run),norm(b[s],b[[1]]))
 }
 cx<-m$Region=="Cx"&m$Age%in%c(4,6)
 B<-bx(cx&m$Genotype=="5xFAD");BB<-bx(cx)
 allcx<-bx(rep(TRUE,nrow(m)));allcx$region<-m$Region;keep0(allcx,"All_regions")
 stopifnot(nrow(B)==26,nrow(BB)==38)
 keep0(data.frame(sample=m[[2]],name=m[[3]],age=m$Age,region=m$Region,run=m$Run,sex=m$Sex,genotype=m$Genotype,sign=m$MeXO4,included_WTcheck=cx),"Cortex_labels")
 a<-tab("^GSE229418_");s<-grep("^(XO4[pn]|WT)[0-9]+_logRPKM$",names(a),value=TRUE)
 CC<-cbind(meta("GSE229418",s,ifelse(startsWith(s,"WT"),"WT",ifelse(startsWith(s,"XO4p"),"pos","neg")),unit="logRPKM"),lib=NA,tmm=NA,extract(a[s],a$Symbol))
 stopifnot(nrow(CC)==16)
 a<-tab("^GSE113539_");s<-names(a)[-1]
 mgi<-read.delim(f("MRK_ENSEMBL.rpt"),quote="",header=FALSE,comment.char="",fill=TRUE,check.names=FALSE)
 sy<-mgi[[2]][match(sub("[.].*$","",a[[1]]),sub(" .*","",mgi[[6]]))]
 D<-cbind(meta("GSE113539",s,ifelse(grepl("MXPos",s),"pos","neg"),ifelse(grepl("IL1B",s),"IL1B","Phe")),norm(a[s],sy))
 keep0(join(list(A,B,subset(CC,group!="WT"),D)),"Sort")
 keep0(join(list(BB,CC)),"With_WT")
 # Spatial samples. Use the distance field, not parameter names inferred from abbreviated titles.
 tx<-lines(f("205048.soft.gz"));titles<-subg(tx,"title");gsm<-subg(tx,"geo_accession")
 unp<-tempfile("lcm");dir.create(unp);on.exit(unlink(unp,recursive=TRUE),add=TRUE)
 tar0<-f("GSE205048_RAW.tar");mem<-utils::untar(tar0,list=TRUE,tar="internal")
 stopifnot(length(mem)==32,all(grepl("^GSM[0-9]+_[A-Za-z0-9._+-]+[.]gz$",mem)),length(titles)==32)
 utils::untar(tar0,exdir=unp,tar="internal")
 ds<-subg(tx,"characteristics_ch1");dist<-sub("^.*: ","",ds[grepl("distance from",ds)])
 group<-ifelse(grepl("control",dist),"WT",ifelse(startsWith(dist,"<"),"near","far"))
 im<-match(gsm,sub("_.*","",mem));stopifnot(!anyNA(im),!anyDuplicated(im),length(dist)==32,sum(group=="near")==8)
 spatial<-many(seq_along(gsm),function(i){
  dt<-read.delim(file.path(unp,mem[im[i]]),quote="",comment.char="",colClasses=c("NULL","NULL","NULL","character",rep("NULL",5),"numeric","NULL","NULL","character"))
  nm<-toupper(dt$gene_id);nm[is.na(nm)]<-"";v<-dt$FPKM;ok<-dt$FPKM_status%in%"OK"&is.finite(v);h<-nm=="HAAO"
  get0<-function(g){ix<-nm==g&ok;if(any(ix))sum(v[ix])else NA_real_}
  x<-vapply(obsgenes,get0,numeric(1))
  cbind(data.frame(sample=gsm[i],mouse=sub(" .*","",titles[i]),age=as.integer(sub(".*- *([0-9]+) mois.*","\\1",titles[i])),distance=dist[i],group=group[i],Haao_isoforms=sum(h),Haao_OK=sum(h&ok),FPKM_total=sum(v[ok])),as.data.frame(t(x)))
 })
 stopifnot(!anyNA(spatial$age))
 keep0(spatial,"Spatial")
 # Human culture context. Keep technical replicates visible, with no inference from their number.
 a<-cs("^GSE165306_Bulk_RNA");s<-names(a)[5:16]
 drug<-cbind(data.frame(sample=s,condition=ifelse(startsWith(s,"Rap"),"Rap_Pam",ifelse(startsWith(s,"hTLR"),"Pam","untreated"))),norm(a[s],a$Gene.Name))
 keep0(drug,"Drug")
 a<-tab("^GSE181153_ADAB_gene");s<-grep("RNA_(iMGL|HMC3)_",names(a),value=TRUE)
 stopifnot(all(s%in%subg(lines(f("181153.soft.gz")),"title")))
 inv<-data.frame(sample=s,cell=ifelse(grepl("_iMGL_",s),"iMGL","HMC3"),condition=ifelse(grepl("_OLGO_",s),"oAb",ifelse(grepl("LPIF",s),"LPIF","PBS")),experiment=sub(".*_S_([0-9]+)[.].*","\\1",s))
 keep0(cbind(inv,norm(a[s],a$hgnc)),"Culture")
 # Raw functional source data. Keep measured percentages separate from transcript libraries.
 xl<-function(i,sh)as.data.frame(readxl::read_excel(one(paste0("MOESM",i,"_")),sheet=sh,col_names=FALSE,.name_repair="minimal"))
 x<-xl(16,"4d")
 stopifnot(x[2,2]=="XO4+",x[2,3]=="XO4-",x[8,2]=="fibrils",x[9,2]=="XO4+",x[9,3]=="XO4-")
 fun<-function(target,r,c)data.frame(target=target,source_row=r,positive=as.numeric(x[r,c]),negative=as.numeric(x[r,c+1]))
 keep0(join(list(fun("Fibrillar_Ab",10:12,2),fun("Synaptosome",3:6,4),fun("E_coli",3:6,2))),"Functional")
 # Check the actual row names of supplementary data before inferring HAAO coverage.
 cov<-xl(3,1);i<-which(toupper(cov[,1])=="HAAO");stopifnot(length(i)==1L)
 hdr<-lines(one("^GSE165306_Single_Cell_Methoxy"))
 feature<-toupper(sub('^"([^"]+)".*$',"\\1",hdr[-1]));ncell<-length(strsplit(hdr[1],",",fixed=TRUE)[[1]])-1L
 keep0(data.frame(feature=key,bulk_annotation=cov[match(key,toupper(cov[,1])),2],sc_rows=length(feature),sc_cells=ncell,sc_present=key%in%feature),"Author_annotations")
}


# ----- 04  batch -----

batchInput<-function(dir){
 d<-read.csv(file1(dir,"^GSE216999.*metadata"),fileEncoding="UTF-8-BOM",na.strings="",check.names=FALSE)
 x<-unique(data.frame(mouse=d$mouse.id,seq=sub(".*_lib","L",d$cell_id)))
 stopifnot(nrow(x)==95,!anyDuplicated(x$mouse))
 keep0(x[order(x$mouse,method="radix"),],"Xeno_run")
}


# ----- 05  xraw -----

# GSE216999. Stream coordinates and align cells by barcode, never by file order.
xenoRaw<-function(dir){
 f<-function(a)file1(dir,paste0("^GSE216999.*",a))
 d<-read.csv(f("metadata"),fileEncoding="UTF-8-BOM",na.strings="",check.names=FALSE)
 b<-read.table(f("RNAcounts_cellbarcodes"),header=TRUE)$x
 g<-read.table(f("RNAcounts_genes"),header=TRUE)$x
 stopifnot(!anyDuplicated(b),!anyDuplicated(d$cell_id),setequal(b,d$cell_id),!anyDuplicated(g))
 d<-d[match(b,d$cell_id),];stopifnot(identical(b,d$cell_id),un(d$mouse.id)==un(d$all))
 owners<-ord(d$mouse.id);ix<-match(d$mouse.id,owners);M<-length(owners)
 info<-d[match(owners,d$mouse.id),c("mouse.id","mouse.genotype","xMG.genotype","xMG.background","injection","age","gender")]
 names(info)<-c("mouse","host","graft","line","injection","age","sex")
 state<-sub("^.*[(](.*)[)]$","\\1",d$cell.state_v2.1)
 state[state=="Transitioning CRM"]<-"Trans"
 lev<-paste(d$mouse.id,state,sep="/");ks<-ord(lev);ic<-match(lev,ks);K<-length(ks)
 u<-match(ks,lev)
 info$n<-tabulate(ix,M)
 tab<-data.frame(mouse=d$mouse.id[u],state=state[u],n=tabulate(ic,K))
 gr<-match(g,obsgenes,nomatch=0L)
 bymouse<-matrix(0,length(g),M,dimnames=list(g,owners))
 bystate<-matrix(0,K,length(obsgenes),dimnames=list(NULL,obsgenes))
 lib<-numeric(K)
 h<-gzfile(f("RNAcounts.mtx"),"rt");on.exit(close(h))
 head0<-readLines(h,n=2);dm<-scan(text=head0[2],what=integer(),quiet=TRUE)
 stopifnot(dm[1]==length(g),dm[2]==length(b),dm[3]==239694655L)
 # MatrixMarket values are ordered by cell. Aggregate a bounded number at a time.
 left<-dm[3];j<-0
 while(left>0L){
  want<-min(left,750000L)
  m<-matrix(scan(h,what=integer(),nmax=3L*want,quiet=TRUE),nrow=3)
  stopifnot(ncol(m)==want,all(m[3,]>0L))
  r<-m[1,];cell<-m[2,];y<-m[3,];j<-j+1L;left<-left-want
  id<-r+(ix[cell]-1L)*length(g)
  # Sorted vector reduction avoids dense cell by gene matrices.
  collapse<-function(id,y){
    o<-order(id,method="radix");id<-id[o];last<-which(!duplicated(id,fromLast=TRUE))
    list(k=id[last],v=diff(c(0,cumsum(as.numeric(y[o]))[last])))
  }
  v<-collapse(id,y);bymouse[v$k]<-bymouse[v$k]+v$v
  s<-ic[cell];v<-collapse(s,y);lib[v$k]<-lib[v$k]+v$v
  ii<-gr[r]>0L;v<-collapse(s[ii]+(gr[r[ii]]-1L)*K,y[ii])
  bystate[v$k]<-bystate[v$k]+v$v
  if(j%%40==0)message("GSE216999: ",dm[3]-left," of ",dm[3]," entries")
 }
 stopifnot(all(lib>0),sum(lib)==sum(bymouse),length(readLines(h,n=1))==0)
 av<-intersect(obsgenes,g)
 stopifnot(same(rowsum(bystate[,av],tab$mouse)[owners,],t(bymouse[av,])))
 info$lib<-colSums(bymouse)
 info$tmm<-edgeR::calcNormFactors(bymouse)
 bystate[,setdiff(obsgenes,g)]<-NA_real_
 keep0(info,"Xeno_hosts");keep0(cbind(tab,lib=lib,bystate),"Xeno_states")
}


# ----- 06  check -----

# Public file cache, optional data extraction, and fidelity checks. No network needed for offline mode.
rawcheck<-function(){
 mode<-Sys.getenv("AD9_506_MODE","offline")
 stopifnot(mode%in%c("offline","external","download","full"))
 if(mode=="offline")return(invisible(NULL))
 dr<-Sys.getenv("AD9_506_RAW",file.path(proj,"Originals"))
 dir.create(dr,recursive=TRUE,showWarnings=FALSE)
 op<-oldto<-options(timeout=max(getOption("timeout"),10800));on.exit(options(oldto),add=TRUE);on.exit(options(op))
 mf<-rd("Downloads")
 if(mode=="external")mf<-mf[mf$included=="yes",]
 stopifnot(!anyDuplicated(mf$file),all(grepl("^[A-Za-z0-9_.-]+$",mf$file)),
    all(grepl("^https://(ftp.ncbi.nlm.nih.gov/|pmc-oa-opendata.s3.amazonaws.com/|www.informatics.jax.org/)",mf$url)))
 for(i in seq_len(nrow(mf))){
  path<-file.path(dr,mf$file[i]);ok<-function(p)file.exists(p)&&file.size(p)==mf$bytes[i]&&unname(tools::md5sum(p))==mf$md5[i]
  if(!file.exists(path)){
   tmp<-tempfile(pattern="fetch_",tmpdir=dr)
   for(j in seq_len(4L)){
    message("Downloading ",mf$file[i]," attempt ",j)
    r<-tryCatch(utils::download.file(mf$url[i],tmp,method="libcurl",mode="wb"),error=function(e){message(conditionMessage(e));1L})
    if(r==0&&ok(tmp))break
    if(j<4)Sys.sleep(2^j)
   }
   if(!ok(tmp)){unlink(tmp);stop("No matching version for ",mf$file[i],". Use the archived input tables (offline mode).")}
   stopifnot(file.rename(tmp,path))
  }
  if(!ok(path))stop("Unexpected file version: ",path,". Please check the cache. No file was overwritten.")
 }
 put(mf,"Source_check",audit)
 if(mode=="download")return(invisible(NULL))
 for(m in c("edgeR","readxl"))if(!requireNamespace(m,quietly=TRUE))stop("Missing ",m)
 dir.create(cache,recursive=TRUE,showWarnings=FALSE)
 preprocess(dr);batchInput(dr)
 if(mode=="full")xenoRaw(dr)
 fi<-list.files(cache,pattern="[.]csv$")
 stopifnot(length(fi)==if(mode=="full")13L else 11L)
 ok<-vapply(fi,function(k){
  rf<-function(p)read.csv(file.path(p,k),check.names=FALSE,na.strings=c("","NA"))
  isTRUE(all.equal(rf(I),rf(cache),tolerance=1e-7))
 },logical(1))
 put(data.frame(file=fi,matches=ok),"Derived_check",audit)
 writeLines(capture.output(sessionInfo()),file.path(audit,"Upstream_session.txt"))
 if(!all(ok))stop("Derived data differ from archived inputs. See Derived_check.csv.")
}
rawcheck()


# ----- 07  exact -----

# Equal weight to each matched stratum. Count the full permutation distribution in two parts.
testB<-function(y,w,blocks){
 stopifnot(length(w)==length(y),length(blocks)==length(y),all(w%in%0:1),all(is.finite(y)))
 groups<-split(seq_along(w),factor(blocks,levels=ord(blocks)))
 groups<-groups[vapply(groups,function(ix)un(w[ix])==2,logical(1))]
 stopifnot(length(groups)>0)
 deltas<-vapply(groups,function(ix)mean(y[ix][w[ix]==1])-mean(y[ix][w[ix]==0]),numeric(1))
 distributions<-lapply(groups,function(ix){
   k<-sum(w[ix]);v<-y[ix];nn<-length(ix)
   s<-combn(nn,k,FUN=function(i)sum(v[i]))
   s/k-(sum(v)-s)/(nn-k)
 })
 aa<-bb<-0
 for(v in distributions[order(lengths(distributions),decreasing=TRUE)]){
  if(length(aa)<=length(bb))aa<-as.vector(outer(aa,v,"+")) else bb<-as.vector(outer(bb,v,"+"))
 }
 lim<-abs(sum(deltas))-1e-10
 total<-length(aa)*as.double(length(bb))
 if(lim<=0)p<-1 else{
  nb<-length(bb)
  p<-sum(findInterval(-lim-aa,sort(bb))+findInterval(-lim+aa,sort(-bb)))/total
 }
 nb<-length(deltas);lo<-hi<-NA_real_
 if(nb>1){h<-qt(.975,nb-1)*sd(deltas)/sqrt(nb);lo<-mean(deltas)-h;hi<-mean(deltas)+h}
 i<-unlist(groups,use.names=FALSE)
 data.frame(n0=sum(w[i]==0),n1=sum(w[i]==1),blocks=nb,positive=sum(deltas>0),negative=sum(deltas<0),
   avg0=mean(y[i][w[i]==0]),avg1=mean(y[i][w[i]==1]),effect=mean(deltas),lo=lo,hi=hi,assignments=total,p=p)
}
lg<-function(y)log2(y+.5)
score6<-function(a){
 use<-function(x)all(is.finite(x))&&sd(x)>0
 safe<-function(g)if(use(a[[g]]))zr(a[[g]])else rep(NA_real_,nrow(a))
 v<-as.data.frame(setNames(lapply(key,safe),key))
 for(m in names(sets)){
   u<-sets[[m]];ii<-vapply(a[u],use,logical(1))
   v[[m]]<-if(mean(ii)>=.70)z(rowMeans(sapply(u[ii],safe)))else NA_real_
 }
 v
}
coverage<-function(a,k){
 many(names(sets),function(m){
  u<-sets[[m]];j<-vapply(a[u],function(x)all(is.finite(x))&&sd(x)>0,logical(1))
  data.frame(analysis=k,set=m,used=sum(j),requested=length(j),pass=mean(j)>=.7,genes=paste(u[j],collapse="|"),omitted=paste(u[!j],collapse="|"))
 })
}
allTerms<-c(key,names(sets))
ax<-function(a,st){
 if(st=="GSE165306")model.matrix(~age+sex+factor(run),a)
 else if(un(a$age)>1)model.matrix(~factor(age),a)else matrix(1,nrow(a),1)
}
contr<-function(a,y,st=a$study[1])fit1(y,ax(a,st),as.numeric(a$group=="pos"))
noNA<-function(t)all(is.finite(t))



# ----- 08  score -----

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


# ----- 09  valid -----

# Independent contrasts. One observation per host except for matched microdissections.
hs<-rd("Xeno_hosts");stt<-rd("Xeno_states");ba<-rd("Xeno_run")
hs$seq<-ba$seq[match(hs$mouse,ba$mouse)]
stopifnot(!anyNA(hs$seq),nrow(hs)==95,sum(hs$n)==127755,all(hs$n>=100),!anyDuplicated(stt[c("mouse","state")]))
agg<-function(cols)rowsum(as.matrix(stt[,cols,drop=FALSE]),stt$mouse)[hs$mouse,,drop=FALSE]
stopifnot(same(agg("n"),hs$n),same(agg("lib"),hs$lib))
hs$raw<-agg("HAAO")[,1]
hs$block<-paste(hs$line,hs$graft,sep="_")
hs$arm<-"excluded";hs$w<-NA_integer_
ia<-hs$age=="3m"&hs$host=="APP-WT"&hs$injection%in%c("oAb","Scr")
ic<-hs$age=="6m"&hs$injection=="None"&hs$host%in%c("APP-NLGF","APP-WT")
hs$arm[ia]<-"Acute";hs$w[ia]<-as.integer(hs$injection[ia]=="oAb")
hs$arm[ic]<-"Chronic";hs$w[ic]<-as.integer(hs$host[ic]=="APP-NLGF")
xkeep<-ave(hs$w,paste(hs$block,hs$arm),FUN=function(w)as.integer(un(w)==2))==1
hs$arm[!xkeep]<-"excluded"
hs<-cbind(hs,as.data.frame(agg(obsgenes)/(hs$lib*hs$tmm)*1e6))
put(hs,"01_Xeno_host_flow")
sp<-rd("Spatial");sp<-subset(sp,age%in%c(8,12)&group!="WT")
sp$w<-as.integer(sp$group=="near");sp$block<-as.character(sp$mouse);sp$arm<-"Proximity"
stopifnot(nrow(sp)==16,all(table(sp$mouse,sp$group)==1),all(sp$Haao_OK==1),!anyNA(sp$HAAO))
vlist<-list(Proximity=sp,Acute=subset(hs,arm=="Acute"),Chronic=subset(hs,arm=="Chronic"))
vs<-lapply(vlist,score6)
internal<-names(vlist)
pr0<-fdr(many(internal,function(k){
 a<-vlist[[k]];r<-testB(lg(a$HAAO),a$w,a$block)
 cbind(data.frame(analysis=k,unit=if(k=="Proximity")"FPKM"else"TMM_CPM",median0=median(a$HAAO[a$w==0]),median1=median(a$HAAO[a$w==1]),ratio_shifted=2^r$effect),r)
}))
put(pr0,"02_HAAO_external");print(pr0)
bl<-many(internal,function(k){
 a<-vlist[[k]]
 many(ord(a$block),function(g){
  d<-a[a$block==g,];m<-d$HAAO[d$w==0];n<-d$HAAO[d$w==1]
  data.frame(analysis=k,block=g,age=d$age[1],n0=length(m),n1=length(n),mean0=mean(m),mean1=mean(n),diff_log=mean(lg(n))-mean(lg(m)),all_exposed_below=max(n)<min(m),all_exposed_above=min(n)>max(m))
 })
})
put(bl,"03_HAAO_matched_blocks");print(bl[,c(1,2,8)])
scores0<-many(internal,function(k){
 a<-vlist[[k]];s<-vs[[k]]
 cbind(a[c("arm","block","mouse","age","w","HAAO")],s[setdiff(names(s),"HAAO")])
})
put(scores0,"04_External_scores")
vf<-many(internal,function(k){
 a<-vlist[[k]];s<-vs[[k]]
 many(setdiff(allTerms,"HAAO"),function(m){
  if(!noNA(s[[m]]))return(NULL)
  cbind(data.frame(analysis=k,term=m,family=if(m%in%targets)"main_sets"else if(m%in%key)"genes"else"other_sets"),testB(s[[m]],a$w,a$block))
 })
})
vf$q<-ave(vf$p,vf$family,FUN=function(p)p.adjust(p,"BH"))
put(vf,"05_External_programs")
vcheck<-many(internal,function(k){
 a<-vlist[[k]];u<-list(log01=log2(a$HAAO+.1),log1=log2(a$HAAO+1),rank=zr(a$HAAO),linear=a$HAAO)
 if(k!="Proximity")u<-c(u,list(CPM=lg(a$raw/a$lib*1e6),UMI_per_100=lg(a$raw/a$n*100)))
 else u<-c(u,list(sum_rescaled=lg(1e6*a$HAAO/a$FPKM_total)))
 many(names(u),function(m)cbind(data.frame(analysis=k,measure=m),testB(u[[m]],a$w,a$block)))
})
put(vcheck,"06_External_scale_checks")
bcheck<-many(c("Acute","Chronic"),function(k){
 a<-vlist[[k]]
 many(c("line_graft","sex_line_graft","run_line_graft","sex_run_line_graft","female_only"),function(t){
  d<-if(t=="female_only")a[a$sex=="F",]else a
  b<-d$block;if(grepl("sex_",t))b<-paste(b,d$sex);if(grepl("run_",t))b<-paste(b,d$seq)
  ok<-any(vapply(split(d$w,b),un,numeric(1))==2)
  if(!ok){v<-testB(lg(a$HAAO),a$w,a$block);v[]<-NA_real_;v$n0<-v$n1<-v$blocks<-0}else v<-testB(lg(d$HAAO),d$w,b)
  cbind(data.frame(analysis=k,match=t,eligible=ok),v)
 })
})
put(bcheck,"07_Xeno_confounding");print(bcheck[,c(1:6,11,15)])
# Additional contrast of APP-NLGF versus APP-NLGF/ApoeKO at six months
c6<-subset(hs,age=="6m"&host%in%c("APP-NLGF","APP-NLGF/ApoeKO"))
comp<-testB(lg(c6$HAAO),as.integer(c6$host=="APP-NLGF"),c6$block)
put(comp,"08_Xeno_host_Apoe_context")
# State composition, pooled decomposition (not a mediation model), state-restricted host estimates.
stateAgg<-merge(stt,hs[c("mouse","arm","block","w")],by="mouse")
stateAgg<-subset(stateAgg,arm!="excluded")
stProp<-many(c("Acute","Chronic"),function(k){
 d<-vlist[[k]];tt<-stateAgg[stateAgg$arm==k,]
 many(ord(tt$state),function(y){
  dd<-tt[tt$state==y,];m<-match(d$mouse,dd$mouse);v<-dd$n[m]/d$n;v[is.na(m)]<-0
  cbind(data.frame(analysis=k,state=y),testB(v*100,d$w,d$block))
 })
})
put(fdr(stProp),"09_Xeno_fractions")
decomp<-many(c("Acute","Chronic"),function(k){
 a<-stateAgg[stateAgg$arm==k,]
 many(c("lib","n"),function(unit){
  fac<-if(unit=="lib")1e6 else 100
  spec<-function(w){
   d<-a[a$w==w,];z<-aggregate(d[c(unit,"HAAO")],d["state"],sum)
   data.frame(state=z$state,count=z$HAAO,weight=z[[unit]]/sum(z[[unit]]),rate=z$HAAO*fac/z[[unit]])
  }
  z<-merge(spec(0),spec(1),by="state",suffixes=c("0","1"))
  z$mix<-(z$weight1-z$weight0)*(z$rate1+z$rate0)/2
  z$within<-(z$rate1-z$rate0)*(z$weight1+z$weight0)/2
  stopifnot(abs(sum(z$mix+z$within)-sum(z$weight1*z$rate1-z$weight0*z$rate0))<1e-8)
  cbind(data.frame(analysis=k,unit=unit),z)
 })
})
put(decomp,"10_Xeno_decomposition")
put(aggregate(cbind(mix,within)~analysis+unit,decomp,sum),"11_Xeno_decomposition_totals")
direct<-many(c("Acute","Chronic"),function(k){
 a<-stateAgg[stateAgg$arm==k&stateAgg$n>=20,]
 many(ord(a$state),function(m){
  d<-a[a$state==m,]
  valid<-un(d$w)==2&&any(vapply(split(d$w,d$block),un,numeric(1))==2)
  if(!valid)return(NULL)
  r<-testB(lg(d$HAAO/d$lib*1e6),d$w,d$block)
  cbind(data.frame(analysis=k,state=m,usable=r$blocks>=3&&min(r$n0,r$n1)>=4),r)
 })
})
direct$q<-NA_real_;ii<-which(direct$usable);direct$q[ii]<-p.adjust(direct$p[ii],"BH")
put(direct,"12_Xeno_within_state")



# ----- 10  sort -----

# Replicate the complete 58-test sorting family before studying heterogeneity.
so<-rd("Sort");sts<-unique(so$study);core<-sts[1:2]
stopifnot(nrow(so)==59,identical(core,c("GSE205803","GSE165306")))
L<-setNames(lapply(sts,function(k)so[so$study==k,]),sts)
sval<-lapply(L,score6)
plotd<-many(sts,function(k)cbind(L[[k]][1:9],sval[[k]]))
put(plotd,"13_Sort_scores")
full<-many(sts,function(k){
 d<-L[[k]];v<-sval[[k]];z0<-score(d);v[c("K","S","B","J")]<-z0[c("K","S","B","J")]
 if(sum(vapply(v[panel$Kyn],noNA,logical(1)))<4)v[c("K","B","J")]<-NA_real_
 for(g in c("NAPRT",panel$Downstream))v[[g]]<-if(noNA(d[[g]])&&sd(d[[g]])>0)zr(d[[g]])else NA_real_
 w<-as.numeric(d$group=="pos");block<-paste(d$age,d$sex,d$run)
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
 many(c("K","S","B","J",targets,panel$Kyn,"NAPRT",panel$Downstream),function(g){
  y<-v[[g]];if(!noNA(y))return(NULL)
  yd<-y-ave(y,block);obs<-sum(wc*yd)/den;perm<-as.numeric(crossprod(W,yd))/den
  cbind(data.frame(study=k,term=g),contr(d,y),data.frame(informative=sum(wc!=0),assignments=nrow(choice),beta_strict=obs,p_perm=mean(abs(perm)>=abs(obs)-1e-10)))
 })
})
stopifnot(nrow(full)==58)
full<-fdr(full);full$q_perm<-p.adjust(full$p_perm,"BH")
put(full,"14_Sort_recheck");print(subset(full,term=="HAAO"))
# Stratum estimates on original expression scales
strat<-many(sts,function(k){
 a<-L[[k]]
 rows<-list(all=rep("all",nrow(a)),stratum=a$age)
 if(k=="GSE165306"){
  rows$sex<-a$sex;rows$age_sex<-paste(a$age,a$sex);rows$age_sex_run<-paste(a$age,a$sex,a$run)
 }
 many(names(rows),function(nm)many(ord(rows[[nm]]),function(m){
  d<-a[rows[[nm]]==m,]
  l<-d$HAAO[d$group=="neg"];h<-d$HAAO[d$group=="pos"]
  comp<-if(k=="GSE229418")identity else lg
  v<-if(length(h)*length(l)>0)mean(comp(h))-mean(comp(l))else NA_real_
  data.frame(study=k,level=nm,label=m,unit=d$unit[1],n0=length(l),n1=length(h),negative=median(l),positive=median(h),delta_log=v)
 }))
})
put(strat,"15_HAAO_strata")
# All age-compatible assignments in the uptake experiment and all age/sex-compatible assignments in 5xFAD.
# These are bounds, never claims that specific anonymous fractions form a pair.
permN<-function(v){if(length(v)==1)return(matrix(v,1,1))
 do.call(rbind,lapply(seq_along(v),function(i)cbind(v[i],permN(v[-i]))))}
bounds<-many(core,function(k){
 d<-L[[k]];block<-paste(d$age,d$sex)
 pairs<-lapply(ord(block),function(g){
   a<-d[d$group=="pos"&block==g,];b<-d[d$group=="neg"&block==g,]
   stopifnot(nrow(a)==nrow(b))
   ip<-permN(seq_len(nrow(a)))
   t(apply(ip,1,function(ix)lg(a$HAAO)-lg(b$HAAO[ix])))
 })
 ids<-as.matrix(expand.grid(lapply(pairs,function(v)seq_len(nrow(v)))))
 W<-do.call(cbind,lapply(seq_along(pairs),function(i)pairs[[i]][ids[,i],,drop=FALSE]))
 stopifnot(diff(range(rowMeans(W)))<1e-9)
 ns<-rowSums(W>0)
 data.frame(study=k,assignments=nrow(W),pairs=ncol(W),avg=mean(W),min_positive=min(ns),max_positive=max(ns),
   min_median=min(apply(W,1,median)),max_median=max(apply(W,1,median)),min_SE=min(apply(W,1,sd))/sqrt(ncol(W)),max_SE=max(apply(W,1,sd))/sqrt(ncol(W)))
})
put(bounds,"16_Pairing_bounds");print(bounds)
# Matched label numbers provided for sensitivity only
lab<-rd("Uptake_labels");dd<-L[[core[1]]];dd$number<-lab$number[match(dd$sample,lab$sample)]
a0<-merge(subset(dd,group=="neg"),subset(dd,group=="pos"),by=c("age","number"),suffixes=c("0","1"))
stopifnot(nrow(a0)==8)
put(a0[c("age","number","sample0","sample1","HAAO0","HAAO1")],"17_Number_alignment_only")
loo<-many(core,function(k){
 a<-L[[k]]
 many(seq_len(nrow(a)),function(i){
  d<-a[-i,];w<-qr.resid(qr(ax(d,k)),as.numeric(d$group=="pos"));data.frame(study=k,removed=a$sample[i],beta=sum(w*zr(d$HAAO))/sum(w*w))
 })
})
put(loo,"18_Leave_one_out")
# Compare slopes with common log scale and separately standardized ranks.
sens<-many(core,function(k){
 a<-L[[k]];y<-a$HAAO
 ref<-intersect(c("RPLP0","TBP","PPIA","POLR2A","YWHAZ","ACTB","RPL13A"),names(a))
 ref<-ref[vapply(a[ref],noNA,logical(1))]
 u<-list(rank=zr(y),log01=log2(y+.1),log05=lg(y),log1=log2(y+1),linear=y,ref_centered=lg(y)-rowMeans(log2(a[ref]+.5)))
 if(k=="GSE165306")u$CPM<-lg(y*a$tmm)
 many(names(u),function(m)cbind(data.frame(study=k,measure=m),contr(a,u[[m]])))
})
put(sens,"19_Scale_sensitivity")
gap<-many(c("rank","log05","ref_centered"),function(m){
 a<-sens[sens$measure==m,];gap0<-diff(a$beta);v<-a$se^2;se0<-sqrt(sum(v));df0<-sum(v)^2/sum(v^2/a$df);h<-qt(.975,df0)*se0
 data.frame(scale=m,difference=gap0,se=se0,df=df0,lo=gap0-h,hi=gap0+h,p=2*stats::pt(-abs(gap0/se0),df0))
})
put(gap,"20_Study_heterogeneity")
iact<-many(core,function(k){
 d<-L[[k]];w<-as.integer(d$group=="pos");b<-as.integer(d$age%in%c("Old","M6"));X<-cbind(ax(d,k),w)
 cbind(data.frame(study=k),fit1(lg(d$HAAO),X,w*b))
})
put(fdr(iact),"21_Age_interaction")
# WT anchor within each study (TMM is re-estimated with WT in the library set).
ww<-rd("With_WT")
wtfit<-fdr(many(unique(ww$study),function(k){
 a<-ww[ww$study==k,]
 many(c("neg-WT","pos-WT","pos-neg"),function(pair){
  j<-strsplit(pair,"-",fixed=TRUE)[[1]];w<-as.numeric(a$group==j[1]);third<-as.numeric(!a$group%in%j)
  y<-if(k=="GSE229418")a$HAAO else lg(a$HAAO)
  cbind(data.frame(study=k,pair=pair,n0=sum(a$group==j[2]),n1=sum(w),median0=median(a$HAAO[a$group==j[2]]),median1=median(a$HAAO[a$group==j[1]])),fit1(y,cbind(ax(a,k),third),w))
 })
}))
put(wtfit,"22_WT_anchor");print(wtfit[c("study","pair","beta","q")])
# Between-gate versus conditional within-gate correlation. No causal interpretation.
cor0<-many(sts,function(k){
 a<-L[[k]];s<-sval[[k]]
 many(names(sets),function(m){
  if(!noNA(s[[m]]))return(NULL)
  many(c("base","with_gate"),function(t){
   x<-ax(a,k);if(t=="with_gate")x<-cbind(x,as.integer(a$group=="pos"))
   r<-qr.resid(qr(x),as.matrix(s[c("HAAO",m)]))
   cbind(data.frame(study=k,target=m,model=t,r=cor(r)[1,2]),fit1(s[[m]],x,s$HAAO))
  })
 })
})
cor0$q<-ave(cor0$p,cor0$model,FUN=function(x)p.adjust(x,"BH"))
put(cor0,"23_Gate_conditioning")
other<-fdr(many(sts,function(k)many(c(names(extra),"TFEB","HIF1A"),function(m){
 y<-sval[[k]][[m]];if(!noNA(y))return(NULL)
 cbind(data.frame(study=k,target=m),contr(L[[k]],y))
})))
put(other,"24_Other_programs")
put(join(list(many(sts,function(k)coverage(L[[k]],k)),many(internal,function(k)coverage(vlist[[k]],k)))),"25_Program_coverage")



# ----- 11  extra -----

# Source data on the percentage of XO4-defined cells reaching the pHrodo-positive gate.
# Fibrillar amyloid is the primary substrate. Other substrates are retained for context.
fun0<-rd("Functional")
fun<-many(unique(fun0$target),function(m){
 a<-fun0[fun0$target==m,];n<-nrow(a)
 x<-a$positive;y<-a$negative;l<-t.test(x,y,var.equal=TRUE)
 ex<-testB(c(y,x),rep(0:1,each=n),rep("all",2*n))
 # Paired sign flips are conditional on an assumed row match and are not the paper's test.
 s<-testB(c(y,x),rep(0:1,each=n),rep(1:n,2))
 data.frame(target=m,n_per_gate=n,negative=mean(y),positive=mean(x),difference_pp=mean(x)-mean(y),
   min_positive=min(x),max_negative=max(y),student_p=l$p.value,exact_unpaired=ex$p,paired_if_ordered=s$p)
})
put(fun,"26_Functional_readouts");print(fun)
contrast6<-many(internal,function(k){
 a<-vlist[[k]]
 many(key,function(g){
  x<-a[[g]];j<-a$w==1
  data.frame(analysis=k,gene=g,observed=sum(is.finite(x)),detected=sum(x>0,na.rm=TRUE),n=nrow(a),med0=median(x[!j]),med1=median(x[j]))
 })
})
put(contrast6,"27_Branch_medians")
ac<-vlist$Acute
strict<-fdr(many(key,function(g){
 v<-ac[[g]];b<-paste(ac$seq,ac$block,ac$sex)
 cbind(data.frame(gene=g),testB(lg(v),ac$w,b))
}))
put(strict,"28_Acute_exact_matching")
# Does the acute contrast depend on a single graft stratum or an excluded two-month pilot?
pilot<-subset(hs,age=="2m");stopifnot(nrow(pilot)==2);pilot$block<-"pilot";pilot$w<-as.numeric(pilot$injection=="oAb")
acloo<-many(c("all_with_pilot",ord(ac$block)),function(b){
 a<-if(b=="all_with_pilot")rbind(ac,pilot)else ac[ac$block!=b,]
 cbind(data.frame(omitted=b),testB(lg(a$HAAO),a$w,a$block))
})
put(acloo,"29_Acute_robustness")
# Formal WT anchors are in table 22. Separate descriptive anatomical and age controls.
allreg<-rd("All_regions")
r0<-many(c("Cx","Cb"),function(r)many(c("M1","M4","M6"),function(t){
 a<-subset(allreg,region==r&age==t&group!="pos")
 d<-a$HAAO[a$group=="neg"];c0<-a$HAAO[a$group=="WT"]
 data.frame(region=r,age=t,n_WT=length(c0),n_5xFAD=length(d),med_WT=median(c0),med_5xFAD_neg=median(d),diff_log=mean(lg(d))-mean(lg(c0)))
}))
put(r0,"30_Region_age_background")
# All available HAAO values were retained, but the exposure series has technical duplicates.
cu<-rd("Culture")
tc<-many(ord(cu$cell),function(k)many(ord(cu$experiment[cu$cell==k]),function(e){
 d<-cu[cu$cell==k&cu$experiment==e,];w<-d$condition!="PBS"
 data.frame(cell=k,experiment=e,condition=unique(d$condition[w]),columns_control=sum(!w),columns_exposed=sum(w),
   control_mean=mean(d$HAAO[!w]),exposed_mean=mean(d$HAAO[w]),difference=mean(d$HAAO[w])-mean(d$HAAO[!w]))
}))
put(tc,"31_Culture_descriptive")
drug<-rd("Drug")
ds<-score6(drug)
drugFit<-fdr(many(c("HAAO","NAMPT","KYNU","QPRT","Lysosome","Response"),function(g){
 y<-if(g%in%key)lg(drug[[g]])else ds[[g]];if(!noNA(y)||sd(y)==0)return(NULL)
 many(c("Pam","Rap_Pam"),function(t){
  control<-if(t=="Pam")"untreated"else"Pam"
  a<-y[drug$condition==t];b<-y[drug$condition==control]
  cbind(data.frame(gene=g,comparison=paste(t,control,sep="_vs_")),testB(c(a,b),rep(c(1,0),each=4),rep("all",8)))
 })
}))
put(drugFit,"32_iMGL_intervention")
# Processed fractions, counterfactual averages and the effect of a residualised sorted-group indicator.
gpartial<-many(core,function(k){
 a<-L[[k]];s<-sval[[k]];X<-ax(a,k)
 many(c("Lysosome","Response","Homeo","Glycolysis","Protease"),function(m){
  r<-qr.resid(qr(X),as.matrix(s[c("HAAO",m)]))
  w<-qr.resid(qr(X),as.numeric(a$group=="pos"))
  model<-outer(w,as.numeric(crossprod(w,r)/sum(w*w)))
  scale0<-prod(sqrt(colSums(r^2)));co<-function(x)sum(x[,1]*x[,2])/scale0
  stopifnot(abs(co(r)-co(model)-co(r-model))<1e-9)
  data.frame(study=k,target=m,baseline_r=co(r),at_gate=co(model),residual_component=co(r-model),conditional_r=cor(r-model)[1,2])
 })
})
put(gpartial,"33_Gate_covariance")
# Additional checks: covariate overlap, alternate rank test, paired spatial consistency.
wp<-many(c("neg-WT","pos-WT","pos-neg"),function(j){
 a<-ww[ww$study=="GSE165306",];g<-strsplit(j,"-",fixed=TRUE)[[1]];d<-a[a$group%in%g,]
 many(c("age_sex","age_sex_run"),function(u){
  b<-paste(d$age,d$sex);if(u=="age_sex_run")b<-paste(b,d$run)
  cbind(data.frame(contrast=j,blocking=u),testB(lg(d$HAAO),as.integer(d$group==g[1]),b))
 })
})
put(wp,"34_WT_overlap")
sx<-many(ord(sp$block),function(k){
 a<-sp[sp$block!=k,];cbind(data.frame(omitted=k),testB(lg(a$HAAO),a$w,a$block))
})
put(sx,"35_Spatial_leave_one_out")
# Compare an acute-only assay with the xenograft plaque context, without combining expression units.
xg<-many(c("Acute","Chronic"),function(k){
 a<-vlist[[k]];b<-a$block
 many(ord(b),function(g){
  d<-a[a$block==g,]
  many(key,function(m){
   u<-d[[m]][d$w==1];v<-d[[m]][d$w==0]
   data.frame(analysis=k,block=g,gene=m,mean0=mean(v),mean1=mean(u),logdiff=mean(lg(u))-mean(lg(v)))
  })
 })
})
put(xg,"36_Xeno_gene_profiles")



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


# ----- 13  f1 -----

# Each raw expression strip uses its own measurement scale.
barAxis<-function(l,r,b,t,ticks,lo,hi){
 f<-xx(l,r,lo,hi)
 for(h in ticks){ln(f(h),b,f(h),t,faint,1);tx(f(h),b-1.4,h,9.6,muted)}
 f
}
sw<-function(x,y,col,span=1.1,rad=.64){
 o<-order(x);a<-x[o];n<-length(a);yy<-rep(0,n)
 for(i in seq_along(a)){
  ix<-which(abs(a-a[i])<.91&seq_along(a)<i)
  poss<-c(0,as.vector(rbind(1:12,-(1:12))))
  yy[i]<-setdiff(poss,yy[ix])[1]
 }
 for(i in seq_along(a))dot(a[i],y+span*yy[i],col,rad)
}
lgd<-function(x,y,c,s){dot(x,y,c,1);tx(x+1.2,y,s,10.5,c,0,2)}
fig1<-function(){
 mark(1,97.6,"a","Haao by age and gate")
 lgd(33,97.4,blue,"Negative");lgd(43.1,97.4,rust,"Positive")
 for(j in 1:2){
  k<-core[j];a<-L[[k]];o<-(j-1)*26.5
  tx(o+1.3,93.55,if(j==1)"Ex vivo Aβ42"else"5xFAD XO4",11.6,ink,0,2)
  tx(o+25.5,93.55,k,10,muted,1)
  ages<-if(j==1)c("Young","Old")else c("M4","M6")
  cut<-if(j==1)c(0,4,8,12,16)else c(0,10,20,30,40)
  f<-xx(76.7,90,0,max(cut)+if(j==1)0 else 2)
  for(t in cut){ln(o+4.25,f(t),o+25.85,f(t),faint);tx(o+3.6,f(t),t,9.6,muted,1)}
  for(i in 1:2){
   x<-o+9.45+(i-1)*10.8
   for(h in 1:2){
    sub0<-a$HAAO[a$age==ages[i]&a$group==c("neg","pos")[h]]
    cx<-x+c(-2.55,2.55)[h]
    for(m in seq_along(sub0))dot(cx+seq(-1.54,1.54,length.out=length(sub0))[m],f(sort(sub0)[m]),c(blue,rust)[h],.86)
    ln(cx-2.05,f(median(sub0)),cx+2.05,f(median(sub0)),ink,2.25)
   }
   tx(x,74.4,if(j==1)c("2 mo","18 mo")[i]else c("4 mo","6 mo")[i],10.1,ink)
  }
  tx(o+14,71.35,if(j==1)"TPM   ·   4 per gate and age"else"TMM CPM   ·   6 or 7 per gate",10.2,muted)
 }
 ln(53.8,69.8,53.8,99)
 mark(55.4,97.6,"b","Robustness to unknown pairs")
 tx(55.6,93.6,"Possible pairs with higher Haao in the positive gate",10.5,muted,0)
 for(j in 1:2){
  d<-bounds[j,];y<-89-(j-1)*10.5;col<-c(blue,rust)[j]
  tx(55.6,y,c("Age matched","Age and sex matched")[j],11.4,col,0,2)
  tx(98.8,y,paste0(d$min_positive,"–",d$max_positive," of ",d$pairs),12.2,col,1,2)
  for(i in seq_len(d$pairs)){
    x<-55.7+(i-.5)*43/d$pairs
    boxg(x,y-3.6,43/d$pairs-.36,2.02,if(i<=d$min_positive)col else if(i<=d$max_positive)alpha1(col,.37)else "#DFE9F0")
  }
  tx(55.65,y-6.55,paste0(format(d$assignments,big.mark=",")," possible assignments"),10.4,muted,0)
 }
 lineH(68.7)
 mark(1,65.8,"c","Acute exposure in human grafts")
 mark(51.2,65.8,"d","Plaque proximity in APP/PS1 mice")
 ln(49.7,35.1,49.7,67.4)
 lgd(2.1,61.85,blue,"Scrambled");lgd(15,61.85,rust,"Aβ oligomers");tx(48.3,61.85,"GSE216999  ·  6 h",10.2,muted,1)
 lgd(52.25,61.85,blue,"Distant");lgd(62.45,61.85,rust,"Near");tx(98.8,61.85,"GSE205048  ·  same mouse",10.2,muted,1)
 f<-barAxis(13.2,47.8,42.25,59.6,seq(4,14,2),3,14)
 b<-ord(ac$block)
 for(i in seq_along(b)){
  a<-ac[ac$block==b[i],];y<-57.8-(i-1)*2.75-ifelse(i>3,.88,0)
  tx(1.4,y,paste0(substr(b[i],1,1),"   ε",substr(b[i],7,7),"/ε",substr(b[i],8,8)),10.6,ink,0,2)
  u<-a$HAAO[a$w==1];v<-a$HAAO[a$w==0]
  ln(f(min(u)),y,f(v),y,"#A8BCC8",2.3)
  dot(f(v),y,blue,.96)
  for(j in 1:2)dot(f(sort(u)[j]),y+c(-.38,.38)[j],rust,.78)
 }
 tx(29.7,38.55,"HAAO  (TMM CPM)",10.5,ink,.5,2)
 tx(24.3,35.8,paste0("6 of 6 strata lower    ·    q = ",codeq(pr0$q[2])),11.5,blue,.5,2)
 f<-barAxis(61,98.1,42.25,59.6,c(0,5,10,15,20,25,30),-.5,32)
 for(i in 1:2){
  a<-subset(sp,age==c(8,12)[i]);ids<-sort(unique(a$mouse))
  tx(51.6,55.3-(i-1)*9,c("8 mo","12 mo")[i],10.8,ink,0,2)
  for(j in 1:4){
    y<-58.45-(j-1)*2.02-(i-1)*9;d<-a[a$mouse==ids[j],];u<-d$HAAO[d$w==1];v<-d$HAAO[d$w==0]
    ln(f(v),y,f(u),y,"#AEC3C9",2.1)
    dot(f(v),y,blue,.84);dot(f(u),y,rust,.84)
  }
 }
 tx(79,38.55,"Haao  (FPKM)",10.5,ink,.5,2)
 tx(75,35.8,paste0("8 of 8 mice higher near plaques    ·    q = ",codeq(pr0$q[1])),11.5,rust,.5,2)
 lineH(33.55)
 mark(1,30.6,"e","Wild-type reference")
 mark(51.2,30.6,"f","HAAO contrasts in external data")
 ln(49.7,1,49.7,32.5)
 tx(1.3,26.8,"5xFAD and WT, 4–6 mo   ·   GSE165306",10.5,muted,0)
 f<-barAxis(12.4,48,8.6,24.1,seq(0,40,10),0,45)
 for(i in 1:3){
  a<-ww$HAAO[ww$group==c("WT","neg","pos")[i]&ww$study==core[2]]
  y<-21.5-(i-1)*5.15;cc<-c(muted,blue,rust)[i]
  tx(1.25,y,c("WT","XO4−","XO4+")[i],11,cc,0,2)
  sw(f(a),y,cc,.93,.63)
  ln(f(median(a)),y-2,f(median(a)),y+2,ink,2.1)
 }
 tx(29.5,4.45,"Haao  (TMM CPM)",10.7,ink,.5,2)
 tx(24.2,1.65,"WT included in TMM normalization",10,muted)
 tx(51.5,26.8,"Contrast",10.6,muted,0,2);tx(79.5,26.8,"Mean difference",10.6,muted,.5,2);tx(98.6,26.8,"BH q",10.6,muted,1,2)
 f<-barAxis(70,90,8.6,24.1,-1:3,-1.2,3)
 ln(f(0),8.6,f(0),24.1,muted,1.1,2)
 for(i in 1:3){
  y<-21.5-(i-1)*5.15;r<-pr0[c(2,1,3)[i],];cc<-c(blue,rust,muted)[i]
  tx(51.45,y,c("Oligomer − Scr","Near − far","NLGF − WT")[i],10.75,ink,0,2)
  ln(f(0),y,f(r$effect),y,cc,3.4);dot(f(r$effect),y,cc,1.15)
  tx(98.7,y,codeq(r$q),11.1,cc,1,2)
 }
 tx(74.8,4.45,"Difference in log₂(expression + 0.5)",10.6,ink,.5,2)
 tx(74.8,1.65,"NLGF versus WT is confounded by sequencing library.",10.1,muted)
}
figOut(Figs,"Figure_1_Context",fig1)


# ----- 14  f2 -----

fig2<-function(){
 mark(1,97.6,"a","Acute response by graft background")
 tx(1.3,93.6,"Oligomer − scrambled peptide    ·    Δ log₂(CPM + 0.5)",10.4,muted,0)
 ln(49.8,63.7,49.8,99)
 groups<-ord(ac$block);disp<-c("KYNU","HAAO","QPRT","NAMPT","AFMID","KMO")
 for(i in 1:6){
  x<-13.1+(i-1)*6.45;y<-85.25-(i-1)*3.45
  if(i%in%c(2,5))tx(x,90.65,paste("Line",substr(groups[i],1,1)),10.65,ink,.5,2)
  tx(x,88.5,paste0("ε",substr(groups[i],7,7),"/ε",substr(groups[i],8,8)),9.65,muted)
  tx(1.3,y,disp[i],10.6,if(i==2)teal else ink,0,4)
  for(j in 1:6){
    z0<-xg$logdiff[xg$gene==disp[i]&xg$block==groups[j]&xg$analysis=="Acute"]
    tile(13.1+(j-1)*6.45,y,6.23,3.21,z0,2,2)
  }
 }
 ln(29.3,87.05,29.3,66.2,"white",2)
 tx(24.7,64.45,"Each stratum contains one control and two exposed hosts.",9.9,muted)
 mark(51.2,97.6,"b","Functional transcript scores")
 tx(51.5,93.6,"Standardized differences within each comparison",10.35,muted,0)
 for(i in 1:4){
  x<-68.1+(i-1)*8.55
  tx(x,89.7,c("Uptake","XO4","6 h","Near")[i],10.45,c(blue,rust,blue,rust)[i],.5,2)
  for(j in 1:6){
   y<-85.25-(j-1)*3.45;g<-c("Lysosome","Protease","Acid","Response","Homeo","Glycolysis")[j]
   if(i==1)tx(51.45,y,c("Lysosome","Proteases","V-ATPase","Response","Homeostatic","Glycolysis")[j],10.3,ink,0,if(j==1)2 else 1)
   if(i<3){
    if(g%in%targets){v<-full[full$study==core[i]&full$term==g,]}else v<-other[other$study==core[i]&other$target==g,]
    z0<-v$beta
   }else{
    v<-vf[vf$analysis==c("Acute","Proximity")[i-2]&vf$term==g,];z0<-v$effect
   }
   boxg(x,y,8.32,3.22,dive(z0,1.9));tx(x,y,paste0(if(abs(z0)<.005)"0.00"else fmt(z0,2),if(v$q<.05)"*"else""),10.6,if(abs(z0)>1.28)"white"else ink,.5,2)
  }
 }
 tx(75,64.45,"* q < 0.05 within the corresponding test family",9.9,muted)
 lineH(62.45)
 mark(1,59.4,"c","Cell states after acute exposure")
 mark(51.1,59.4,"d","Haao and lysosomal transcripts")
 ln(49.8,29.8,49.8,61.2)
 lgd(2.15,55.8,blue,"Scrambled");lgd(15.5,55.8,rust,"Oligomer");tx(48.2,55.8,"Mean fraction (%)",10.5,muted,1)
 yall<-stProp[stProp$analysis=="Acute",]
 f<-barAxis(10.3,46.8,36.9,53.2,c(0,15,30,45,60),0,60)
 for(i in 1:5){
  y<-51.7-(i-1)*3.3;st<-c("HM","CRM-2","DAM","TRM","Trans")[i];q<-yall[yall$state==st,]
  tx(1.35,y,st,10.25,ink,0,2)
  for(j in 1:2){
   w<-f(c(q$avg0,q$avg1)[j]);u<-y+c(.61,-.61)[j]
   ln(f(0),u,w,u,c(blue,rust)[j],5);dot(w,u,c(blue,rust)[j],.73)
  }
 }
 tx(24.8,32.4,"Five states shown   ·   host-weighted averages",10.1,muted)
 tx(51.55,55.8,"Partial correlation, r",10.35,muted,0)
 lgd(69.65,55.8,muted,"Base");lgd(79.3,55.8,teal,"Gate adjusted")
 f<-barAxis(66.4,97,36.9,53.2,seq(-.8,.8,.4),-.85,.85)
 ln(f(0),36.9,f(0),53.2,muted,1.35,2)
 for(i in 1:4){
  y<-51-(i-1)*4;d<-cor0[cor0$study==sts[i]&cor0$target=="Lysosome",]
  tx(51.4,y,sts[i],10.25,ink,0,if(i<3)2 else 1)
  ln(f(d$r[1]),y,f(d$r[2]),y,"#A6BCC5",2.5);dot(f(d$r[1]),y,muted,1.05,"white");dot(f(d$r[2]),y,teal,1)
 }
 tx(75.1,32.4,"No gate-adjusted association passed correction.",10.1,muted)
 lineH(29.65)
 mark(1,26.65,"e","Ex vivo phagocytosis in 5xFAD microglia")
 lgd(60.5,26.5,blue,"XO4−");lgd(69.2,26.5,rust,"XO4+");tx(98.6,26.55,"Source data, Fig. 4d",10.05,muted,1)
 for(i in 1:3){
  o<-(i-1)*33.4
  if(i>1)ln(o-.35,1.5,o-.35,23.9)
  tx(o+1.32,22.5,c("Fibrillar Aβ","Synaptosomes","E. coli particles")[i],11.75,ink,0,2)
  tx(o+31.65,22.5,paste0("n = ",fun$n_per_gate[i]),10.5,muted,1)
  q<-fun0[fun0$target==fun$target[i],]
  cut<-list(c(0,5,10,15,20),c(70,80,90,100),seq(0,40,10))[[i]]
  f<-barAxis(o+2.55,o+30.45,10,19.45,cut,min(cut),max(cut))
  for(j in 1:2){
   y<-c(16.92,12.6)[j];v<-q[[c("negative","positive")[j]]];co<-c(blue,rust)[j]
   sw(f(v),y,co,.96,.81)
   ln(f(mean(v)),y-1.52,f(mean(v)),y+1.52,ink,1.7)
  }
  tx(o+16.5,5.4,paste0(sprintf("%.2f",fun$negative[i]),"%    →    ",sprintf("%.2f",fun$positive[i]),"%"),11.5,teal,.5,2)
 }
 tx(50,1.75,"pHrodo-positive cells (%)   ·   vertical marks show means   ·   assay samples are not linked to RNA libraries",10.4,muted)
}
figOut(Figs,"Figure_2_Function",fig2)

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
 stopifnot(length(ids)==36,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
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
 stopifnot(all(file.copy(file.path(Figs,c("Figure_1_Context.png","Figure_2_Function.png")),
                     file.path(medias,c("image1.png","image2.png")))))
 mem<-list.files(tmpd,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
 zip_files(file.path(out,"Report","AD9_Stage5_0_6_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_6_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_6_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 36 tables. Results written to ",out)
 invisible(out)
}
  main()
})
