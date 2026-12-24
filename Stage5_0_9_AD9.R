# AD9  |  R source only  |  A09
# Local input directory: AD9_Stage5_0_9/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_9.zip
# Archive SHA-256: 762d51da78ca9e544bacded6af105f8f1418e7f045f311c3bd89978f3f22cdd8
# Original R SHA-256: ed54ef64085e491bec5160262457167bbcd8ac97146e4bbe311a0b4af04ee512
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9  | Stage 5.0.9  |  Human AD plaque niches, KYNU, microglia and perivascular macrophages
# source("E:/AD9/Stage5_0_9_AD9.R", encoding="UTF-8")
# Standard R >= 4.3, with Cairo. Requires no network or R packages by default.
# Optional: set AD9_509_MODE=full for GEO, CODEX-CNS and CELLxGENE extraction.
# This mode needs edgeR, Matrix and hdf5r. AD9_509_RAW sets the download cache.
# AD9_509_MODE=external rebuilds LCM and CODEX-CNS from the nine included files.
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
 RNGkind('Mersenne-Twister','Inversion','Rejection')
 oldcoll<-Sys.getlocale('LC_COLLATE')
 invisible(Sys.setlocale('LC_COLLATE','C'))
 on.exit(invisible(Sys.setlocale('LC_COLLATE',oldcoll)),add=TRUE)
 root<-Sys.getenv("AD9_ROOT","E:/AD9/")
 dir.create(root,showWarnings=FALSE,recursive=TRUE)
 stopifnot(dir.exists(root));root<-normalizePath(root,winslash="/")
 wd<-setwd(root);on.exit(setwd(wd),add=TRUE)
 proj<-file.path(root,"AD9_Stage5_0_9")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="f15ae6644a3c660872157721cfc9c674")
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

words<-function(x)strsplit(x," ",fixed=TRUE)[[1]]
ord<-function(x)sort(unique(as.character(x)),method="radix")
join<-function(x){x<-do.call(rbind,unname(x));rownames(x)<-NULL;x}
many<-function(x,f)join(lapply(x,f))
put<-function(x,n,d=O)write.csv(x,file.path(d,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
kv<-function(x,n)put(x,n,cache)
rd<-function(n)read.csv(file.path(I,paste0(n,".csv")),check.names=FALSE,na.strings=c("NA",""),stringsAsFactors=FALSE)
z<-function(x)as.numeric(scale(x))
lg<-function(x)log2(x+.5)
sel<-function(x,v){
 a<-match(v,rownames(x));a[v%in%rownames(x)[duplicated(rownames(x))]]<-NA_integer_
 b<-t(x[a,,drop=FALSE]);colnames(b)<-v;as.data.frame(b)
}
readgz<-function(f){con<-gzfile(f,"rt");on.exit(close(con));readLines(con,encoding="UTF-8",warn=FALSE)}
soft<-function(dr,id)readgz(file.path(dr,paste0(id,".soft.gz")))
fld<-function(x,lab){pre<-paste0("!Sample_",lab," = ");substring(x[startsWith(x,pre)],nchar(pre)+1L)}
pick<-function(x,lab)substring(x[startsWith(x,paste0(lab,": "))],nchar(lab)+3L)



# ----- 02  stats -----

# Exact paired, two-sided sign randomization, split in halves.
paired<-function(d){
 d<-d[is.finite(d)];n<-length(d)
 stopifnot(n>=2,n<=30)
 e<-mean(d);se<-sd(d)/sqrt(n);h<-qt(.975,n-1)*se
 sums<-function(x)Reduce(function(s,v)c(s+v,s-v),x,init=0)
 a<-sums(d[seq_len(n%/%2)]);b<-sums(d[-seq_len(n%/%2)])
 cutoff<-abs(sum(d))-1e-10
 hits<-if(cutoff<=0)2^n else sum(findInterval(-cutoff-a,sort(b))+findInterval(-cutoff+a,sort(-b)))
 data.frame(n=n,plus=sum(d>1e-10),minus=sum(d< -1e-10),mean=e,median=median(d),se=se,lo=e-h,hi=e+h,
  loo_min=min((sum(d)-d)/(n-1)),loo_max=max((sum(d)-d)/(n-1)),assignments=2^n,extreme=hits,p=hits/2^n)
}
bh<-function(t){t$q<-p.adjust(t$p,"BH");t}
withinBH<-function(t,id){t$q<-ave(t$p,id,FUN=function(x)p.adjust(x,"BH"));t}


# ----- 03  method -----

# Summary functions for small paired experiments and independent donor comparisons.
mavg<-function(x,key){z<-rowsum(x,key,reorder=TRUE);z/as.numeric(table(key)[rownames(z)])}
rate<-function(x,l)as.matrix(x)/l*1e6
pn<-function(n,dat){put(dat,n);invisible(dat)}
outRead<-function(i){
 s<-list.files(O,sprintf("^%02d_",i),full.names=TRUE);stopifnot(length(s)==1)
 read.csv(s,check.names=FALSE,na.strings=c("NA",""))
}


# ----- 04  panel -----

# Targets and comparison genes are not used to define the two-lineage reference.
mGenes<-words("P2RY12 TMEM119 SALL1 GPR34 P2RY13 CX3CR1 HEXB OLFML3 SIGLEC8 SLC2A5")
pGenes<-words("CD163 MRC1 LYVE1 F13A1 CD163L1 COLEC12 STAB1 FOLR2 MS4A4A SIGLEC1")
vGenes<-words("PECAM1 CLDN5 VWF KDR EMCN RGS5 PDGFRB ACTA2 TAGLN COL4A1")
aGenes<-words("C1QA C1QB C1QC CSF1R AIF1 SPI1 TREM2 TYROBP CD14 MSR1 APOE GPNMB SPP1 LPL CD9 ITGAX CD68 LYZ B2M CD74 PTPRC ITGAM FCGR3A LGALS3")
tests<-words("KYNU AFMID KMO HAAO QPRT NAMPT NADSYN1")
ask9<-unique(c(tests,mGenes,pGenes,vGenes,aGenes))



# ----- 05  h5 -----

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


# ----- 06  atlas -----

# Donor x published state sums with reference cell counts and unmodified raw library size.
aggregateAtlas<-function(path,nm){
 h<-hdf5r::H5File$new(path,"r");on.exit(h$close_all())
 obs<-function(n)readV(h,paste0("obs/",n))
 id<-as.character(obs("donor_id"));ty<-obs("cell_type");st<-obs("subclass");dx<-obs("disease")
 so<-if("Source"%in%names(h[["obs"]]))as.character(obs("Source"))else rep("All",length(id))
 stopifnot(length(id)==if(nm=="Frozen")289279 else 543012,!anyNA(id),!anyNA(st),!anyNA(ty))
 stopifnot(all(ty%in%c("microglial cell","perivascular macrophage")))
 co<-paste(so,id,sep=".");dn<-ord(co)
 a0<-data.frame(study=nm,bank=so,donor=sprintf("%s%04d",substr(nm,1,1),match(co,dn)),diagnosis=dx,
       type=ifelse(ty=="microglial cell","Mic","PVM"),state=st)
 a0$donor<-paste0(if(nm=="Frozen")"N"else"C",substring(a0$donor,2))
 lab<-paste(a0$donor,a0$diagnosis,a0$type,a0$state);keys<-ord(lab);pos<-match(lab,keys)
 a<-a0[match(keys,lab),];a$n<-tabulate(pos,length(keys));stopifnot(nrow(unique(a0))==nrow(a))
 g<-readV(h,"raw/var/feature_name");blk9<-blk(h[["raw/X"]],length(g))
 ii<-match(ask9,g);stopifnot(all(!is.na(ii[1:7])),!anyDuplicated(g[g%in%ask9]))
 ix<-ii[!is.na(ii)]
 d<-matrix(0,length(keys),length(ix),dimnames=list(NULL,ask9[!is.na(ii)]));p<-d;lib<-rep(0,length(keys))
 for(start9 in seq(1,length(id),by=2000)){
   end9<-min(length(id),start9+1999L)
   u<-blk9(start9,end9);k<-pos[start9:end9]
   vv<-as.matrix(Matrix::t(u[ix,,drop=FALSE]))
   add<-rowsum(cbind(Matrix::colSums(u),vv,vv>0),k,reorder=FALSE)
   jj<-as.integer(rownames(add))
   lib[jj]<-lib[jj]+add[,1];d[jj,]<-d[jj,]+add[,1+seq_along(ix)]
   p[jj,]<-p[jj,]+add[,1+length(ix)+seq_along(ix)]
   if(start9%%50000==1)message(nm," cells or nuclei ",end9)
 }
 stopifnot(all(lib>0),all(d>=p),all(p<=a$n))
 colnames(p)<-paste0("det_",colnames(p))
 kv(cbind(a,lib,d,p),nm)
 kv(data.frame(gene=ask9,row=ii,unique=!is.na(ii)),paste0(nm,"Panel"))
}

clinical<-function(path){
 h<-hdf5r::H5File$new(path,"r");on.exit(h$close_all())
 obs<-function(k)readV(h,paste0("obs/",k))
 co<-paste(obs("Source"),obs("donor_id"),sep=".")
 u<-unique(data.frame(donor=sprintf("C%04d",match(co,ord(co))),bank=obs("Source"),diagnosis=obs("disease"),cerad=obs("CERAD"),braak=obs("Braak"),sex=obs("sex"),PMI=obs("PMI"),age_stage=obs("development_stage"),site=obs("Sequencing")))
 stopifnot(!anyDuplicated(u$donor),nrow(u)==137)
 kv(u[order(u$donor,method="radix"),],"FreshDonor")
}


# ----- 07  cortex -----

readCortex<-function(dr){
 s<-soft(dr,226901)
 ann<-fld(s,"characteristics_ch1")
 m<-data.frame(sample=fld(s,"title"),gsm=fld(s,"geo_accession"),dx=pick(ann,"pathology"),label=pick(ann,"sample type"),sex=pick(ann,"Sex"),apoe=pick(ann,"apoe status"))
 tr<-read.delim(file.path(dr,"GSE226901_counts.txt.gz"),row.names=1,check.names=FALSE)
 stopifnot(setequal(names(tr),m$sample),nrow(m)==58,!anyDuplicated(m$sample))
 m$donor<-sub("_.*","",m$sample);m$zone<-c(GM_close="PP",GM_far="A",GM_plaque="P",GM_tangle="NFT",GM="CTRL",reference="Tech")[m$label]
 m$depth<-colSums(tr[m$sample]);m$used<-m$zone!="Tech"
 kv(m,"LCM_samples")
 m<-m[m$used,];mat<-as.matrix(tr[m$sample]);storage.mode(mat)<-"double"
 gt<-read.delim(file.path(dr,"V31.txt.gz"),header=FALSE,quote="",comment.char="",colClasses=c("character","character",rep("NULL",12)))
 gt<-unique(gt);ind<-match(rownames(mat),gt[,1])
 # The deposited matrix uses versioned Ensembl IDs. A base ID is only used when its version is absent.
 miss<-is.na(ind);simple<-function(y)sub("[.].*","",y)
 ind[miss]<-match(simple(rownames(mat)[miss]),simple(gt[,1]))
 code<-gt[ind,2]
 pass<-rowSums(sweep(mat,2,m$depth,"/")*1e6>=1)>=4
 g<-data.frame(id=rownames(mat),gene=code,above=pass,exact=!miss)
 kv(g[which(code%in%ask9),],"LCM_features")
 rownames(mat)<-code
 m$tmm<-edgeR::calcNormFactors(mat)
 m$filtered_eff<-colSums(mat[pass,])*edgeR::calcNormFactors(mat[pass,])
 stopifnot(!anyNA(m$zone),all(table(m$zone)==c(10,8,10,10,10)),all(sel(mat,ask9)$HAAO>0))
 kv(cbind(m,sel(mat,ask9)),"LCM_counts")
}


# ----- 08  nuc -----

# Use sparse HDF5 chunks to sum integer UMIs by original sample and cell label.
readNuc<-function(dr,unzipped=NULL){
 if(is.null(unzipped)){
  unzipped<-tempfile(fileext=".h5ad");on.exit(unlink(unzipped),add=TRUE)
  a<-gzfile(file.path(dr,"GSE243292_ADsnRNAseq_GEO.h5ad.gz"),"rb");b<-file(unzipped,"wb")
  tryCatch(repeat{u<-readBin(a,"raw",n=8388608L);if(!length(u))break;writeBin(u,b)},finally={close(a);close(b)})
 }
 f<-hdf5r::H5File$new(unzipped,"r");on.exit(f$close_all(),add=TRUE,after=FALSE)
 meta<-function(m)f[[paste0("obs/__categories/",m)]][][1L+f[[paste0("obs/",m)]][]]
 d<-data.frame(donor=paste0("N",meta("sampleID")),path=meta("atscore"),type=meta("final_celltype"),APOE_genotype=meta("apoe"),TREM2_variant=meta("trem2"))
 lab<-paste(d$donor,d$type);lev<-ord(lab);ix<-match(lab,lev);d0<-d[match(lev,lab),];d0$n<-tabulate(ix,length(lev))
 g<-f[["var/genename"]][];eg<-f[["var/Ensembl"]][]
 ip<-f[["X/indptr"]][]
 stopifnot(!anyNA(d),nrow(unique(d))==length(lev),length(lev)==105,nrow(d)==122606,sum(d$type=="Mic")==3982,
   length(g)==26423,ip[1]==0,length(ip)==nrow(d)+1,tail(ip,1)==138925244,hdf5r::h5attr(f[["X"]],"encoding-type")=="csr_matrix")
 sums<-hit<-matrix(0,nrow=length(g),ncol=length(lev),dimnames=list(g,lev))
 X<-f[["X/data"]];J<-f[["X/indices"]]
 for(i in seq(1,nrow(d),by=2000L)){
   rr<-i:min(i+1999L,nrow(d));ii<-(ip[i]+1L):ip[max(rr)+1L]
   ro<-J[ii]+1L;v<-X[ii];stopifnot(all(v>0),all(v==floor(v)),all(ro>=1&ro<=length(g)))
   cell<-rep.int(rr,diff(ip)[rr])
   stopifnot(!anyDuplicated(ro+length(g)*(cell-i)))
   pos<-ro+length(g)*(ix[cell]-1L);o<-order(pos,method="radix");p0<-pos[o];end<-which(!duplicated(p0,fromLast=TRUE));idx<-p0[end]
   sums[idx]<-sums[idx]+diff(c(0,cumsum(as.numeric(v[o]))[end]))
   hit[idx]<-hit[idx]+diff(c(0,end))
 }
 stopifnot(sum(hit)==tail(ip,1),all(colSums(sums)>0))
 d0$lib<-colSums(sums)
 d0$tmm<-edgeR::calcNormFactors(sums)
 kv(cbind(d0,sel(sums,ask9)),"Background")
 kv(data.frame(gene=ask9,ensembl=eg[match(ask9,g)],rows=sapply(ask9,function(q)sum(g==q))),"BackgroundPanel")
}


# ----- 09  codex -----

# Published CODEX-CNS files. The original Leiden integers are not final anatomical labels.
codexIn<-function(dr){
 h<-hdf5r::H5File$new(file.path(dr,"figure7_mg_raw.h5ad"),"r");on.exit(h$close_all())
 ob<-function(s)h[[paste0("obs/",s)]][]
 ca<-function(s)ob(paste0("__categories/",s))[ob(s)+1L]
 d<-read.csv(file.path(dr,"figure7_clusters.csv"),fileEncoding="UTF-8",check.names=FALSE)
 names(d)<-c("id","x","y","Area","areaUM","donor","group","parent","distance","centroids","region","cluster")
 d<-d[match(ob("_index"),as.character(d$id)),]
 nm<-h[["var/_index"]][];v<-t(h[["X"]][,]);colnames(v)<-nm
 dst<-grep("^Distance to nearest Plaque",names(h[["obs"]]),value=TRUE)
 stopifnot(nrow(d)==48146L,!anyNA(d$id),!anyDuplicated(d$id),all(as.character(d$id)==ob("_index")),
   all(d$donor==ca("ImageID")),all(d$region==ca("Region")),max(abs(d$x-ob("spatial_X")))<.01,
   max(abs(d$y-ob("spatial_Y")))<.01,identical(is.na(d$distance),is.na(ob(dst))),max(abs(d$distance-ob(dst)),na.rm=TRUE)<.01,!"KYNU"%in%nm)
 kv(cbind(d[c("id","x","y","areaUM","donor","group","distance","centroids","region","cluster")],as.data.frame(v,check.names=FALSE)),"Spatial")
 b<-many(c("3155","2997","3196","3280"),function(s){
  a<-read.csv(file.path(dr,paste0(s,"_detections.csv")),check.names=FALSE)
  names(a)<-sub("Claudin-5","Claudin5",names(a))
  nm<-c("IBA1","CD163","TMEM119","CD31","CD34","CollagenIV","Claudin5")
  dat<-a[paste0(nm,"_positive")];names(dat)<-nm;stopifnot(all(as.matrix(dat)%in%0:1))
  cbind(data.frame(field=paste0("F",s),cell=a$cell),dat)
 })
 kv(b,"Vascular")
}


# ----- 10  check -----

# Public file cache, optional data extraction, and fidelity checks. No network needed for offline mode.
rawcheck<-function(){
 mode<-Sys.getenv("AD9_509_MODE","offline")
 stopifnot(mode%in%c("offline","external","download","full"))
 if(mode=="offline")return(invisible(NULL))
 dr<-Sys.getenv("AD9_509_RAW",file.path(proj,"Originals"))
 dir.create(dr,recursive=TRUE,showWarnings=FALSE)
 op<-oldto<-options(timeout=max(getOption("timeout"),10800));on.exit(options(oldto),add=TRUE);on.exit(options(op))
 mf<-rd("Downloads")
 if(mode=="external")mf<-mf[mf$included=="yes",]
 stopifnot(!anyDuplicated(mf$file),all(grepl("^[A-Za-z0-9_.-]+$",mf$file)),
    all(grepl("^https://(ftp.ncbi.nlm.nih.gov/|raw.githubusercontent.com/BaharehAjami/CODEX-CNS/|hgdownload.soe.ucsc.edu/|datasets.cellxgene.cziscience.com/)",mf$url)))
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
 for(m in c("edgeR","hdf5r",if(mode=="full")"Matrix"))if(!requireNamespace(m,quietly=TRUE))stop("Missing ",m)
 dir.create(cache,recursive=TRUE,showWarnings=FALSE)
 readCortex(dr);codexIn(dr);invisible(gc())
 if(mode=="full"){
   readNuc(dr);invisible(gc())
   aggregateAtlas(file.path(dr,"ice.h5ad"),"Frozen");invisible(gc())
   clinical(file.path(dr,"fresh.h5ad"))
   aggregateAtlas(file.path(dr,"fresh.h5ad"),"Fresh");invisible(gc())
 }
 fi<-list.files(cache,pattern="[.]csv$")
 stopifnot(length(fi)==if(mode=="full")12L else 5L)
 ok<-vapply(fi,function(k){
  rf<-function(p)read.csv(file.path(p,k),check.names=FALSE,na.strings=c("","NA"))
  isTRUE(all.equal(rf(I),rf(cache),tolerance=1e-7))
 },logical(1))
 put(data.frame(file=fi,matches=ok),"Derived_check",audit)
 writeLines(capture.output(sessionInfo()),file.path(audit,"Upstream_session.txt"))
 if(!all(ok))stop("Derived data differ from archived inputs. See Derived_check.csv.")
}
rawcheck()


# ----- 11  space -----

# Spatial protein data. No expression imputation, no conversion of CD163 into a lineage call.
cs<-rd("Spatial");va<-rd("Vascular")
stopifnot(nrow(cs)==48146,!anyDuplicated(cs$id),!anyNA(cs$distance[cs$group=="AD"]))
ad<-subset(cs,group=="AD")
cuts<-function(v){
 u<-log1p(v);br<-seq(min(u),max(u),length.out=257)
 h<-hist(u,br,plot=FALSE);s<-cumsum(h$counts*h$mids);n<-cumsum(h$counts)
 i<-which(n>0&n<length(u))
 q<-n[i]*(length(u)-n[i])*(s[i]/n[i]-(sum(h$counts*h$mids)-s[i])/(length(u)-n[i]))^2
 expm1(br[1+i[which.max(q)]])
}
label<-function(m,p)ifelse(m,ifelse(p,"Dual","TMEM"),ifelse(p,"CD163","Low"))
pheno<-c("TMEM","CD163","Dual","Low")
classify<-function(d,scale=1){
 m<-cuts(d$TMEM119)*scale;p<-cuts(d$CD163)*scale
 d$cut_M<-m;d$cut_P<-p;d$phenotype<-label(d$TMEM119>m,d$CD163>p)
 d
}
spgroup<-function(u,scale=1)many(split(u,paste(u$donor,u$region)),function(v)classify(v,scale))
ads<-spgroup(ad)
ads$bin<-cut(ads$distance,c(-1,0,20,50,100,Inf),labels=c("0","0-20","20-50","50-100","100+"))
pn("01_CODEX_coverage",many(split(cs,paste(cs$donor,cs$region)),function(a){
 data.frame(donor=a$donor[1],region=a$region[1],cells=nrow(a),distanceAvailable=sum(is.finite(a$distance)),near=sum(a$distance<=20,na.rm=TRUE),far=sum(a$distance>50,na.rm=TRUE))
}))
pn("02_CodeX_AD_cells",ads[c("donor","id","x","y","region","distance","bin","cluster","cut_M","cut_P","TMEM119","CD163","phenotype")])
pn("03_Distance_composition",many(split(ads,paste(ads$donor,ads$region,ads$bin)),function(a){
 z<-as.numeric(table(factor(a$phenotype,pheno)))
 data.frame(donor=a$donor[1],region=a$region[1],bin=a$bin[1],phenotype=pheno,total=nrow(a),n=z,pct=100*z/nrow(a))
}))
deltaSpace<-function(u,near=20,far=50,scale=1,one=FALSE){
 a<-if(one)u[u$centroids==1&is.finite(u$centroids),]else u;a<-spgroup(a,scale)
 many(split(a,paste(a$donor,a$region)),function(z){
  n<-z$distance<=near;f<-z$distance>far
  stopifnot(sum(n)>0,sum(f)>0)
  e<-function(b){
    h<-as.numeric(table(factor(z$phenotype[b],pheno)))
    100*c(h,h[1]+h[3],h[2]+h[3])/sum(h)
  }
  data.frame(donor=z$donor[1],region=z$region[1],scale=scale,near=near,far=far,one=one,n_near=sum(n),n_far=sum(f),
   phenotype=c(pheno,"TMEM_all","CD163_all"),near_pct=e(n),far_pct=e(f),diff_pp=e(n)-e(f))
 })
}
sp0<-deltaSpace(ad)
sp1<-join(list(sp0,deltaSpace(ad,10),deltaSpace(ad,30),deltaSpace(ad,0),deltaSpace(ad,20,75),deltaSpace(ad,scale=.75),deltaSpace(ad,scale=1.25),deltaSpace(ad,one=TRUE)))
pn("04_Spatial_donors",sp0)
spstat<-many(split(sp1,with(sp1,paste(scale,near,far,one,region,phenotype))),function(t){
 cbind(t[1,c("region","scale","near","far","one","phenotype")],data.frame(near_pct=mean(t$near_pct),far_pct=mean(t$far_pct)),paired(t$diff_pp))
})
spstat<-withinBH(spstat,with(spstat,paste(region,scale,near,far,one,phenotype%in%pheno)))
pn("05_Spatial_sensitivity",spstat)
spm<-subset(spstat,region=="GM"&near==20&far==50&scale==1&!one)
pn("06_Gray_primary",spm)
# Check trends using unthresholded protein values. Means are evaluated within donor-region.
pp9<-c("TMEM119","CD163","CD14","CD68","CD74","IBA1","CD11b","CD11c","HLA-DR","CD45")
inten<-many(split(ads,paste(ads$donor,ads$region)),function(z){
 many(pp9,function(g){
   v<-log2(1+z[[g]]);b<-z$distance<=20;f<-z$distance>50
   data.frame(donor=z$donor[1],region=z$region[1],marker=g,avgNear=mean(v[b]),avgFar=mean(v[f]),contrast=mean(v[b])-mean(v[f]))
 })
})
pn("07_Protein_by_donor",inten)
u<-many(split(inten,paste(inten$region,inten$marker)),function(t)cbind(t[1,c("region","marker")],paired(t$contrast)))
pn("08_Protein_contrasts",withinBH(u,u$region))
pn("09_Cluster_audit",many(split(ads,ads$cluster),function(a){
 cbind(data.frame(cluster=a$cluster[1],n=nrow(a)),as.data.frame(as.list(colMeans(a[pp9])),check.names=FALSE),as.data.frame(as.list(100*prop.table(table(factor(a$phenotype,pheno))))))
}))
# Binary calls are a separate segmentation. No key linking them to the per-cell plaque distances was assumed.
va<-subset(va,IBA1==1)
va$phenotype<-label(va$TMEM119==1,va$CD163==1)
va$hits<-rowSums(va[c("CD31","CD34","CollagenIV","Claudin5")])
vtab<-many(split(va,va$field),function(a)many(1:3,function(k)many(pheno,function(b){
 y<-a$hits[a$phenotype==b]
 data.frame(field=a$field[1],min_hits=k,phenotype=b,n=length(y),hit=sum(y>=k),pct=100*mean(y>=k))
})))
pn("10_Vascular_codetection",vtab)
pn("11_Vascular_contrasts",many(1:3,function(k)many(c("CD163","Dual","Low"),function(b){
 t<-vtab[vtab$min_hits==k,];d<-t[t$phenotype==b,];u<-t[t$phenotype=="TMEM",];stopifnot(identical(d$field,u$field))
 cbind(data.frame(min_hits=k,relative_to_TMEM=b,pct=mean(d$pct),tm_pct=mean(u$pct)),paired(d$pct-u$pct))
})))
print(spm[,c("phenotype","near_pct","far_pct","mean","plus","p","q")])



# ----- 12  count -----

# Aggregate donor x type after summing states. Keep observed molecule shares distinct from CPM contrasts.
na9<-rd("Frozen");ca9<-rd("Fresh")
stopifnot(sum(na9$n)==289279,sum(ca9$n)==543012)
ok9<-intersect(names(na9),names(ca9))
a9<-rbind(na9[ok9],ca9[ok9])
stopifnot(all((a9$state=="PVM")==(a9$type=="PVM")),all(ask9[1:27]%in%ok9))
a9<-a9[a9$bank%in%c("M","R","VA","RS"),]
banks<-c("M","R","VA","RS")
stopifnot(nrow(unique(a9[c("donor","bank","diagnosis")]))==length(unique(a9$donor)))
don9<-ord(a9$donor);d9<-a9[match(don9,a9$donor),c("donor","study","bank","diagnosis")]
sum9<-function(rows){
 t<-rowsum(as.matrix(a9[rows,7:ncol(a9)]),a9$donor[rows])
 b<-t[match(don9,rownames(t)),,drop=FALSE];b[is.na(b)]<-0;rownames(b)<-don9;as.data.frame(b)
}
mic<-sum9(a9$type=="Mic");pvm<-sum9(a9$type=="PVM")
d9$nm<-mic$n;d9$np<-pvm$n;d9$lm<-mic$lib;d9$lp<-pvm$lib
d9$ad<-d9$diagnosis=="Alzheimer disease";d9$pass<-pmin(d9$nm,d9$np)>=20
iq<-d9$pass&d9$ad
frac9<-function(x,y)ifelse(x+y==0,NA_real_,100*x/(x+y))
c9<-function(v)as.numeric(v)
obs9<-function(g){
 u<-mic[[g]];v<-pvm[[g]];ind<-paste0("det_",g)
 m<-u/mic$lib*1e6;p<-v/pvm$lib*1e6
 cbind(d9,data.frame(gene=g,M=u,P=v,mCPM=m,pCPM=p,Mic_n=frac9(mic$n,pvm$n),Mic_RNA=frac9(mic$lib,pvm$lib),
   Mic_UMI=frac9(u,v),Mic_det=frac9(mic[[ind]],pvm[[ind]]),Mic_equalRNA=frac9(m,p),
   Mic_equalN=frac9(u/mic$n,v/pvm$n),threshold_RNA=frac9(p,m),CPMdiff=m-p))
}
ky<-obs9("KYNU")
pn("12_Donor_recovery",ky)
ad9<-subset(ky,ad&pass)
pn("13_KYNU_primary_donors",ad9)
mean9<-function(z)mean(z,na.rm=TRUE)
med9<-function(z)median(z,na.rm=TRUE)
s9<-function(t){
 g<-t$Mic_UMI;pos<-sum(g>50,na.rm=TRUE);neg<-sum(g<50,na.rm=TRUE)
 data.frame(bank=t$bank[1],gene=t$gene[1],n=nrow(t),inform=sum(is.finite(g)),m_n=sum(t$nm),p_n=sum(t$np),m_counts=sum(t$M),p_counts=sum(t$P),
   m_cpm=mean9(t$mCPM),p_cpm=mean9(t$pCPM),Mic_n=mean9(t$Mic_n),Mic_RNA=mean9(t$Mic_RNA),pooled=frac9(sum(t$M),sum(t$P)),
   mean=mean9(g),median=med9(g),q25=quantile(g,.25,na.rm=TRUE),q75=quantile(g,.75,na.rm=TRUE),Mic_det=mean9(t$Mic_det),
   equalN=mean9(t$Mic_equalN),equalRNA=mean9(t$Mic_equalRNA),threshold=mean9(t$threshold_RNA),
   M_majority=pos,P_majority=neg,P_rate_higher=sum(t$CPMdiff<0),both=sum(t$CPMdiff<0&g>50,na.rm=TRUE),
   p=if((pos+neg)>0)binom.test(pos,pos+neg)$p.value else 1)
}
set.seed(50901)
boot9<-function(g,B=5000L){
 x<-g[is.finite(g)];n<-length(x);s<-colMeans(matrix(x[sample.int(n,n*B,replace=TRUE)],nrow=n))
 v<-quantile(s,c(.025,.975));data.frame(B=B,lo=v[1],hi=v[2])
}
pm9<-bh(many(banks,function(b){
 t<-ad9[ad9$bank==b,];cbind(s9(t),boot9(t$Mic_UMI))
}))
pn("14_KYNU_source_shares",pm9)
pn("15_Threshold_sensitivity",many(c(1,10,20,50),function(k)many(banks,function(b){
 v<-ky[ky$ad&ky$bank==b,];t<-v[pmin(v$nm,v$np)>=k,]
 if(nrow(t)==0)return(NULL)
 cbind(data.frame(cut=k,eligible=nrow(v)),s9(t))
})))
pn("16_Panel_shares",bh(many(c(tests,"P2RY12","TMEM119","CD163","MRC1"),function(g){
 t<-obs9(g);many(banks,function(b)s9(t[iq&t$bank==b,]))
})))
# Separately quantify donor-specific counts from each published cell state, retaining zeros for missing states.
dstate<-many(c("Homeo","Adapt","ADAM","Prolif","exAM","PVM"),function(k){
 v<-sum9(a9$state==k)
 data.frame(donor=don9[iq],bank=d9$bank[iq],state=k,n=v$n[iq],UMI=v$KYNU[iq],lib=v$lib[iq],
   cell_pct=(100*v$n/(mic$n+pvm$n))[iq],KYNU_pct=(100*v$KYNU/(mic$KYNU+pvm$KYNU))[iq],CPM=(1e6*v$KYNU/v$lib)[iq])
})
pn("17_State_counts",dstate)
pn("18_State_contributions",many(split(dstate,paste(dstate$bank,dstate$state)),function(a){
 cbind(a[1,c("bank","state")],data.frame(n=nrow(a),recovered=sum(a$n>0),cells=sum(a$n),KYNU=sum(a$UMI),mean_cells=mean(a$cell_pct),mean_KYNU=mean9(a$KYNU_pct),med_KYNU=med9(a$KYNU_pct)))
}))
pn("19_Recovery_flow",many(banks,function(b)many(c("Alzheimer disease","normal"),function(d){
 a<-ky[ky$bank==b&ky$diagnosis==d,]
 data.frame(bank=b,dx=d,donors=nrow(a),missingMic=sum(a$nm==0),missingPVM=sum(a$np==0),included=sum(a$pass),
          mic_umi_all=sum(a$M),pvm_umi_all=sum(a$P),pooled_all=frac9(sum(a$M),sum(a$P)),mean_paired=mean9(a$Mic_UMI[a$pass]))
})))
print(pm9[,c("bank","n","m_counts","p_counts","m_cpm","p_cpm","mean","median","M_majority","P_rate_higher","both","q","lo","hi")])



# ----- 13  attrib -----

# Sensitivity model. Fit two unnormalised RNA coefficients for genes expected to be lineage informative.
# The target is excluded from fit. These coefficients are not calibrated cell numbers.
lc<-rd("LCM_counts");bg<-subset(rd("Background"),path=="A+T+" & type!="Mic")
hmark<-c(mGenes,pGenes);hp<-c(hmark,tests)
stopifnot(!anyNA(lc[hp]),!anyNA(bg[hp]),!any(hmark%in%tests))
lb9<-rate(lc[hp],lc$depth*lc$tmm)
bg9<-apply(mavg(rate(bg[hp],bg$lib),bg$type),2,max)
avg9<-function(b){
 i<-which(iq&d9$bank==b)
 cbind(Mic=colMeans(rate(mic[i,hp],mic$lib[i])),PVM=colMeans(rate(pvm[i,hp],pvm$lib[i])))
}
r9<-lapply(setNames(banks,banks),avg9);base9<-r9[["M"]]
panelAudit<-many(banks,function(b){
 x<-r9[[b]][hmark,];m<-ifelse(hmark%in%mGenes,x[,1],x[,2])
 o<-rowSums(x)-m
 data.frame(bank=b,gene=hmark,assigned=ifelse(hmark%in%mGenes,"Mic","PVM"),mic=x[,1],pvm=x[,2],
    peak_nonmyeloid=bg9[hmark],ratio=(m+1)/(o+1),bg_ratio=(m+1)/(bg9[hmark]+1))
})
panelAudit$pass<-with(panelAudit,ratio>=1.5&bg_ratio>=4&pmax(mic,pvm)>=20)
keep<-subset(panelAudit,bank=="M"&pass)$gene
stopifnot(sum(keep%in%mGenes)>=2,sum(keep%in%pGenes)>=2)
panelAudit$chosen<-panelAudit$gene%in%keep
pn("20_Reference_markers",panelAudit)
print(keep)
# Two-column non-negative least squares. Row scaling balances genes and lineage panel sizes.
fit9<-function(ref,X,G=keep){
 A<-ref[G,,drop=FALSE]
 sc<-apply(A,1,max)*sqrt(ifelse(G%in%mGenes,sum(G%in%mGenes),sum(G%in%pGenes)))
 A<-A/sc;Y<-t(X[,G,drop=FALSE])/sc
 H<-crossprod(A);b<-crossprod(A,Y)
 w<-solve(H,b);a<-w[1,]<0;c<-w[2,]<0
 stopifnot(!any(a&c))
 w[1,a]<-0;w[2,a]<-b[2,a]/H[2,2];w[2,c]<-0;w[1,c]<-b[1,c]/H[1,1]
 stopifnot(all(w>=-1e-9),all(H%*%w-b>= -1e-7))
 den<-colSums(Y^2)
 data.frame(wMic=w[1,],wPVM=w[2,],pMicRNA=frac9(w[1,],w[2,]),
   MicPred=w[1,]*ref["KYNU",1],PVMPred=w[2,]*ref["KYNU",2],
   pMic=frac9(w[1,]*ref["KYNU",1],w[2,]*ref["KYNU",2]),
   error=sqrt(colSums((A%*%w-Y)^2)/den))
}
# Donor-level observed pools, never used for marker selection outside the source bank.
val9<-many(banks,function(b){
 i<-which(iq&d9$bank==b)
 X<-rate(mic[i,hp]+pvm[i,hp],mic$lib[i]+pvm$lib[i])
 z<-fit9(base9,X)
 cbind(data.frame(bank=b,donor=d9$donor[i],train=b=="M",observedRNA=ky$Mic_RNA[i],observed=ky$Mic_UMI[i]),z)
})
pn("21_Mixture_validation",val9)
cor9<-function(x,y)if(sd(x)==0||sd(y)==0)NA_real_ else cor(x,y,method="spearman")
pn("22_Mixture_accuracy",many(banks,function(b){
 u<-val9[val9$bank==b,]
 data.frame(bank=b,n=nrow(u),training=b=="M",observedRNA=mean(u$observedRNA),predictedRNA=mean(u$pMicRNA),
   maeRNA=mean(abs(u$observedRNA-u$pMicRNA)),rhoRNA=cor9(u$observedRNA,u$pMicRNA),
   observed=mean(u$observed),predicted=mean(u$pMic),bias=mean(u$pMic-u$observed),MAE=mean(abs(u$pMic-u$observed)),
   rho=cor9(u$observed,u$pMic),boundary=sum(u$pMic<1e-8|u$pMic>99.999999),medError=median(u$error))
}))
don9t<-paste0("AD",1:10);ii9<-function(k)match(paste(don9t,k),paste(lc$donor,lc$zone))
ix9<-unlist(lapply(c("A","PP","P"),ii9),use.names=FALSE)
refModel<-function(label="M",r=base9,G=keep,mm=1,pp=1){
 Y<-lb9
 Y[ii9("P"),mGenes]<-Y[ii9("P"),mGenes]/mm
 Y[ii9("P"),pGenes]<-Y[ii9("P"),pGenes]/pp
 z<-fit9(r,Y[ix9,],G)
 cbind(data.frame(model=label,donor=lc$donor[ix9],zone=lc$zone[ix9],measured=lb9[ix9,"KYNU"]),z)
}
fitLC<-refModel()
pn("23_LCM_fit",fitLC)
pn("24_LCM_level",many(c("A","PP","P"),function(k){
 z<-fitLC[fitLC$zone==k,]
 data.frame(zone=k,n=nrow(z),mean=mean(z$pMic),median=median(z$pMic),mMajor=sum(z$pMic>50),
   loQuart=quantile(z$pMic,.25),hiQuart=quantile(z$pMic,.75),medError=median(z$error),
   lowerBound=sum(z$pMic<1e-8),upperBound=sum(z$pMic>99.999999),observed=mean(z$measured),fitted=mean(z$MicPred+z$PVMPred))
}))
increments<-function(z){
 a<-z[z$zone=="A",];p<-z[z$zone=="P",];stopifnot(identical(a$donor,p$donor))
 x<-p$MicPred-a$MicPred;y<-p$PVMPred-a$PVMPred
 data.frame(model=a$model,donor=a$donor,obs=p$measured-a$measured,dMic=x,dPVM=y,dTotal=x+y,
            change_pp=p$pMic-a$pMic,coreMic=p$pMic,farMic=a$pMic,errP=p$error,errA=a$error,
            bothPositive=x>0&y>0,incrementMic=ifelse(x>0&y>0,frac9(x,y),NA_real_))
}
inc9<-increments(fitLC);pn("25_Core_increment",inc9)
summInc<-function(z){
 a<-increments(z)
 data.frame(model=a$model[1],coreMean=mean(a$coreMic),farMean=mean(a$farMic),coreMed=median(a$coreMic),nM=sum(a$coreMic>50),coreBoundary=sum(a$coreMic<1e-7|a$coreMic>99.999999),
   deltaPP=mean(a$change_pp),obs=mean(a$obs),Mic=mean(a$dMic),PVM=mean(a$dPVM),total=mean(a$dTotal),bothPos=sum(a$bothPositive),meanAmongPos=mean9(a$incrementMic),
   nPosM=sum(a$dMic>0),nPosP=sum(a$dPVM>0),medianError=median(a$errP),rhoChange=cor9(a$obs,a$dTotal))
}
alt9<-join(list(many(banks,function(b)summInc(refModel(b,r9[[b]]))),
 many(keep,function(g)summInc(refModel(paste0("drop_",g),G=setdiff(keep,g)))),
 summInc(refModel("no_CD163_MRC1",G=setdiff(keep,c("CD163","MRC1")))),
 summInc(refModel("pairs",G=c("P2RY12","TMEM119","CD163","MRC1"))),
 summInc(refModel("all20",G=hmark))))
pn("26_Reference_sensitivity",alt9)
pert9<-many(c(.5,.75,1,1.5,2),function(x)many(c(.5,.75,1,1.5,2),function(y){
 cbind(data.frame(Mic_mult=x,PVM_mult=y),summInc(refModel("hypothesis",mm=x,pp=y)))
}))
pn("27_Induction_grid",pert9)
# Donor-level contrasts in tissue. Separate individual markers and independent vascular control sets.
mods9<-list(Mic=intersect(keep,mGenes),PVM=intersect(keep,pGenes),Endothelium=vGenes[1:5],Mural=vGenes[6:9],Vessel=vGenes)
all9<-unique(c(hmark,vGenes,tests))
L9<-lg(rate(lc[all9],lc$depth*lc$tmm))
scores9<-cbind(L9,sapply(mods9,function(g)rowMeans(L9[,g,drop=FALSE])))
Ds<-scores9[ii9("P"),]-scores9[ii9("A"),]
pn("28_Paired_tissue",cbind(data.frame(donor=don9t),as.data.frame(Ds)))
statT<-many(colnames(Ds),function(g)cbind(data.frame(gene=g,family=if(g%in%tests)"target"else if(g%in%names(mods9))"module"else"marker"),paired(Ds[,g])))
pn("29_Tissue_changes",withinBH(statT,statT$family))
# Exact rank association conditional on observed ranks, n=10, all 10! permutations.
xcor<-function(x,y){
 x<-rank(x)-5.5;y<-rank(y)-5.5
 den<-sqrt(sum(x^2)*sum(y^2));rho<-sum(x*y)/den
 stopifnot(length(x)==10,den>0)
 # Count dot products by subset, including all permutations of observations with tied values.
 a<-list("0"=1)
 X<-as.integer(x*2);Y<-as.integer(y*2);stopifnot(all(x*2==X),all(y*2==Y))
 lim<-sum(abs(X))*max(abs(Y));mid<-lim+1L
 A<-matrix(0,nrow=2L*lim+1L,ncol=1024);A[mid,1]<-1
 for(i in 0:1022){
  b<-bitwAnd(i,2^(0:9))!=0;j<-sum(b)+1
  h<-which(A[,i+1]>0)
  for(k in which(!b)){
   t<-i+2^(k-1)+1;w<-h+X[j]*Y[k]
   A[w,t]<-A[w,t]+A[h,i+1]
  }
 }
 stopifnot(sum(A[,1024])==factorial(10))
 sum(A[abs(seq_len(nrow(A))-mid)>=abs(sum(X*Y)),1024])/factorial(10)
}
pn("30_Tissue_covariation",bh(many(names(mods9),function(g){
 x<-Ds[,"KYNU"];y<-Ds[,g];r<-sapply(1:10,function(i)cor9(x[-i],y[-i]))
 data.frame(set=g,rho=cor9(x,y),loo_min=min(r),loo_max=max(r),p=xcor(x,y))
})))
# Direct per-donor co-direction check. Alternative predictions are not a measured fraction of the bulk increase.
print(outRead(22)[,c("bank","n","observed","predicted","MAE","rho","medError")]);print(outRead(24))
print(alt9[1:4,c("model","coreMean","farMean","Mic","PVM","total","obs","bothPos","medianError")]);print(outRead(30))



# ----- 14  extras -----

# Secondary regional pathology contrasts. Respect the atlas-specific increasing CERAD scale 1...4.
cd9<-rd("FreshDonor");vx<-ky[match(cd9$donor,ky$donor),]
stopifnot(identical(cd9$bank,vx$bank),nrow(cd9)==137)
cd9$age<-as.numeric(sub("^([0-9]+).*","\\1",cd9$age_stage))
cd9$ok<-cd9$cerad%in%1:4&vx$pass&is.finite(vx$Mic_UMI)&is.finite(cd9$age)&cd9$PMI>0
cd9$logPMI<-log2(cd9$PMI)
cd9$logDepthM<-log2(vx$lm/vx$nm);cd9$logDepthP<-log2(vx$lp/vx$np)
cd9$logMic<-lg(vx$mCPM);cd9$logPVM<-lg(vx$pCPM)
cd9$contrast<-cd9$logMic-cd9$logPVM
cd9$share<-vx$Mic_UMI;cd9$nShare<-vx$Mic_n;cd9$rShare<-vx$Mic_RNA
pn("31_Fresh_pathology",cd9)
fitpath9<-function(a,k,y){
 a<-subset(a,ok)
 if(k=="braak")a<-subset(a,braak%in%0:6)
 if(k=="AD")a<-subset(a,diagnosis=="Alzheimer disease")
 if(k=="age65")a<-subset(a,age>=65)
 a$y<-a[[y]]
 co<-c("cerad","age","sex","bank","site","logPMI","logDepthM","logDepthP",if(k=="braak")"braak")
 co<-co[vapply(a[co],function(j)length(unique(j))>=2,logical(1))]
 a<-a[complete.cases(a[c(co,"y")]),]
 m<-lm(reformulate(co,response="y"),data=a)
 x<-model.matrix(m);h<-hatvalues(m)
 stopifnot(max(h)<.99999,m$rank==ncol(x))
 inv<-solve(crossprod(x));e<-resid(m)/(1-h)
 se<-sqrt(diag(inv%*%crossprod(x*e)%*%inv))["cerad"]
 b<-coef(m)["cerad"];df<-df.residual(m);c0<-qt(.975,df)*se
 data.frame(model=k,outcome=y,n=nrow(x),n1=sum(a$cerad==1),n2=sum(a$cerad==2),n3=sum(a$cerad==3),n4=sum(a$cerad==4),
   beta=b,se=se,lo=b-c0,hi=b+c0,maxhat=max(h),p=2*pt(-abs(b/se),df))
}
vp9<-many(c("all","age65","braak","AD"),function(k)many(c("share","nShare","rShare","logMic","logPVM","contrast"),function(y)fitpath9(cd9,k,y)))
vp9<-withinBH(vp9,vp9$model)
pn("32_CERAD_models",vp9)
pn("33_CERAD_levels",many(split(subset(cd9,ok),subset(cd9,ok)$cerad),function(t){
 data.frame(cerad=t$cerad[1],n=nrow(t),nAD=sum(t$diagnosis=="Alzheimer disease"),meanAge=mean(t$age),meanShare=mean(t$share),medShare=median(t$share),mean_logMic=mean(t$logMic),mean_logPVM=mean(t$logPVM))
}))
pn("34_Relative_markers",bh(many(c("Mic-PVM","Mic-Vessel","PVM-Vessel","KYNU-Mic","KYNU-PVM","KYNU-Vessel"),function(k){
 v<-strsplit(k,"-",fixed=TRUE)[[1]]
 cbind(data.frame(contrast=k),paired(Ds[,v[1]]-Ds[,v[2]]))
})))
# Within-donor calibration for sensitivity, with no fitting of the target to plaque cores.
cal9<-many(banks,function(b){
 z<-refModel(b,r9[[b]]);a<-z[z$zone=="A",];p<-z[z$zone=="P",]
 fac<-a$measured/(a$MicPred+a$PVMPred)
 mp<-fac*(p$MicPred-a$MicPred);pp<-fac*(p$PVMPred-a$PVMPred)
 data.frame(bank=b,donor=a$donor,dist=a$measured,core=p$measured,factor=fac,observed=p$measured-a$measured,dM=mp,dP=pp,
     modeled_delta=mp+pp,err=p$measured-a$measured-mp-pp,model_log=lg(a$measured+mp+pp)-lg(a$measured),obs_log=lg(p$measured)-lg(a$measured))
})
pn("35_Distant_calibration",cal9)
pn("36_Calibration_error",bh(many(banks,function(b){
 z<-cal9[cal9$bank==b,]
 cbind(data.frame(bank=b,obs=mean(z$observed),mic=mean(z$dM),pvm=mean(z$dP),pred=mean(z$modeled_delta),MAE=mean(abs(z$err)),
   rho=cor9(z$observed,z$modeled_delta),observed_log=mean(z$obs_log),predicted_log=mean(z$model_log)),paired(z$obs_log-z$model_log))
})))
pn("37_Equalization",many(banks,function(b){
 t<-subset(ad9,bank==b)
 many(c("Mic_n","Mic_RNA","Mic_UMI","Mic_det","Mic_equalN","Mic_equalRNA","threshold_RNA"),function(g){
   k<-t[[g]];cbind(data.frame(bank=b,measure=g,n=sum(is.finite(k)),mean=mean9(k),median=med9(k),over50=sum(k>50,na.rm=TRUE)),boot9(k))
 })
}))
# No inference of an individual spatial cell's lineage. Describe both overlap directions.
pn("38_Overlaps",many(banks,function(b){
 t<-ad9[ad9$bank==b,];data.frame(bank=b,n=nrow(t),both=sum(t$Mic_UMI>50&t$CPMdiff<0),
   MicMajor_MicRateHigh=sum(t$Mic_UMI>50&t$CPMdiff>0),PVMmajor_MicRateHigh=sum(t$Mic_UMI<50&t$CPMdiff>0),
   PVMmajor_PVMRateHigh=sum(t$Mic_UMI<50&t$CPMdiff<0),equal_or_missing=sum(t$Mic_UMI==50|t$CPMdiff==0|!is.finite(t$Mic_UMI)))
}))
print(vp9[vp9$model=="all",c("outcome","n","beta","p","q")])

# Within each donor, test the direction of the concentration difference separately from the count share.
set.seed(50939)
pn("39_CPM_contrasts",bh(many(banks,function(b){
 t<-ad9[ad9$bank==b,];d<-t$pCPM-t$mCPM
 hi<-sum(d>0);lo<-sum(d<0)
 cbind(data.frame(bank=b,n=nrow(t),P_higher=hi,M_higher=lo,ties=sum(d==0),
   mean_P_minus_M=mean(d),median_P_minus_M=median(d),mean_log_difference=mean(lg(t$pCPM)-lg(t$mCPM)),
   p=binom.test(hi,hi+lo)$p.value),boot9(d))
})))
# Historical family audit. Only the previous-stage P values enter these three alternative corrections.
pr9<-rd("Prior507")
old9<-pr9$study=="LCM"&pr9$term=="KYNU"&pr9$contrast=="P_A"
sca9<-function(j){
 stopifnot(sum(old9)==1L,all(j[old9]))
 p.adjust(pr9$p[j],"BH")[old9[j]]
}
ep9<-pr9$contrast=="P_A";se9<-ep9&pr9$term!="HAAO"
cur9<-subset(outRead(29),gene=="KYNU")
stopifnot(nrow(pr9)==72L,sum(ep9)==24L,sum(se9)==22L,abs(cur9$p-pr9$p[old9])<1e-12,
 abs(sca9(ep9)-pr9$q_endpoint24[old9])<1e-10,abs(sca9(rep(TRUE,72))-pr9$q_all72[old9])<1e-10)
put(data.frame(endpoint="LCM KYNU P-A",scope=c("509_targets","507_secondary_endpoints","507_all_endpoints","507_all_contrasts"),
  tests=c(7L,22L,24L,72L),p=cur9$p,q=c(cur9$q,sca9(se9),sca9(ep9),sca9(rep(TRUE,72)))),"Multiplicity",audit)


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
 pal<-grDevices::colorRampPalette(c("#AD3E26","#DF8C65","#FAE2D8","#FCFCFA","#CDE9E5","#53AB9E","#006358"))(201)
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
 boxg(x,y,w,h,dive(r,limit));tx(x,y,if(round(r,dig)==0)sprintf(paste0("%.",dig,"f"),0)else fmt(r,dig),10.6,if(abs(r)>.66*limit)"white"else ink,.5,2)
}
alpha1<-function(x,a=.6)grDevices::adjustcolor(x,alpha.f=a)
codeq<-function(v)ifelse(v<1e-4,formatC(v,format="e",digits=1),sprintf("%.4f",v))
axis1<-function(f,t,b,cuts){
 for(k in cuts){ln(f(k),b,f(k),t,if(k==0)muted else faint,1,if(k==0)2 else 1);tx(f(k),b-1.55,sprintf("%.1f",k),10,muted)}
}


# ----- 16  f1 -----

nt<-function(x,y,s)tx(x,y,s,10.4,muted,0)
key9<-function(x,y,s,c){dot(x,y,c,1.07);tx(x+1.3,y,s,10.6,ink,0,2)}
names9<-c(TMEm="TMEM119 only",CD163="CD163 only",Dual="Dual positive",Low="Double low")
labs9<-c("TMEM119 only","CD163 only","Dual positive","Double low")
pal9<-c(teal,rust,purple,"#B4C6CC");bins9<-c("TMEM","CD163","Dual","Low")
fmt1<-function(x)sprintf("%.1f",x)
figA<-function(){
 mark(1,97.7,"a","Myeloid cells and Aβ plaque proximity in frontal cortex")
 tx(99,97.7,"CODEX-CNS   ·   4 AD donors",11,muted,1,2)
 key9(2,94.2,"0–20 µm",rust);key9(17,94.2,">20–50 µm",amber);key9(34,94.2,">50 µm",blue)
 nt(56,94.2,"Gray matter");dot(68,94.2,"#CDD9DD",1.08);nt(69.4,94.2,"White matter")
 a<-outRead(2)
 for(i in 1:4){
  t<-subset(a,donor==paste0("AD-",i));s<-t$region=="GM"
  col<-ifelse(!s,"#DCE5E9",ifelse(t$distance<=20,rust,ifelse(t$distance<=50,amber,blue)))
  w<-min(22/diff(range(t$x)),18/diff(range(t$y))/1.059)
  x<-12.8+24.8*(i-1);k<-order(s,-t$distance)
  grid::grid.points((x+(t$x[k]-mean(range(t$x)))*w)/100,(82.7-(t$y[k]-mean(range(t$y)))*w*1.059)/100,default.units="npc",pch=16,size=grid::unit(.53,"mm"),gp=grid::gpar(col=col[k]))
  tx(x,71.6,sprintf("AD-%d    ·    %s GM cells",i,format(sum(s),big.mark=",")),10.5,ink,.5,2)
 }
 lineH(69.15)
 mark(1,66.6,"b","Gray matter phenotypes by distance")
 mark(59.5,66.6,"c","Within-donor shifts")
 for(i in 1:4)key9(c(2,18.3,32.4,46.4)[i],63.1,labs9[i],pal9[i])
 nt(59.8,63.1,"Near minus far   ·   percentage points")
 b<-subset(outRead(4),region=="GM")
 for(i in 1:4){
  y<-58.9-(i-1)*5.92
  tx(1.1,y,paste0("AD-",i),10.3,ink,0,2)
  z<-b[b$donor==paste0("AD-",i),];z<-z[match(bins9,z$phenotype),]
  for(j in 1:2){
   r<-if(j==1)z$near_pct else z$far_pct;u<-12.6;yy<-y+if(j==1)1.17 else -1.17
   tx(11.5,yy,c("Near","Far")[j],9.6,muted,1)
   for(k in 1:4){
    width<-r[k]*.444;boxg(u+width/2,yy,width-.04,2.03,pal9[k])
    if(k==1)tx(u+1.2,yy,sprintf("%.1f%%",r[k]),9.4,"white",0,2)
    u<-u+width
   }
  }
 }
 ln(58.35,36.5,58.35,68)
 f<-xx(73,94.8,-25,25)
 for(t in c(-20,-10,0,10,20)){ln(f(t),39.6,f(t),60.5,if(t==0)muted else faint,1,if(t==0)2 else 1);tx(f(t),38.15,t,9.7,muted)}
 for(i in 1:4){
  y<-58.45-5.45*(i-1);r<-b$diff_pp[b$phenotype==bins9[i]]
  tx(59.6,y,labs9[i],9.7,ink,0)
  ln(f(min(r)),y,f(max(r)),y,faint2,1.9)
  for(j in 1:4)dot(f(r[j]),y+c(-.84,-.28,.28,.84)[j],pal9[i],.91,if(i==4)muted else pal9[i])
  tx(99,y,fmt(mean(r),1),10.1,ink,1,2)
 }
 lineH(35.8);ln(48.1,1,48.1,35.2)
 mark(1,33.2,"d","Vascular marker co-detection")
 nt(1.2,29.7,"IBA1-positive segments   ·   at least 2 of 4 markers")
 d<-subset(outRead(10),min_hits==2)
 for(i in 1:4){
  y<-23.5-4.5*(i-1);z<-subset(d,phenotype==bins9[i]);tx(1.2,y,labs9[i],10.5,ink,0,2)
  for(j in 1:4){
   x<-19.2+(j-1)*7.6
   if(i==1)tx(x,27,sub("F","",z$field[j]),10,muted,.5,2)
   t<-z$pct[j];boxg(x,y,7.4,4.27,grDevices::colorRampPalette(c("#EDF5F5","#006D66"))(101)[round(t)+1])
   tx(x,y,fmt1(t),11.2,if(t>45)"white"else ink,.5,2)
  }
 }
 nt(1.2,6.2,"Percent within each phenotype and specimen.")
 nt(1.2,3.5,"Separate segmentation without plaque distances.")
 mark(49.6,33.2,"e","Paired expression in plaque cores")
 nt(49.8,29.7,"Superior temporal gyrus   ·   core minus distant tissue")
 e<-outRead(29);t<-e[match(c("KYNU","Mic","PVM","Endothelium","Mural","Vessel"),e$gene),]
 f<-xx(67.6,90.5,-.4,2.1)
 for(k in c(0,1,2)){ln(f(k),7,f(k),25.7,if(k==0)muted else faint,1,if(k==0)2 else 1);tx(f(k),5.45,k,10,muted)}
 tx(98.6,26.8,"BH q",10,muted,1,2)
 for(i in 1:6){
  y<-24.3-(i-1)*3.2;co<-c(ink,teal,rust,blue,purple,muted)[i]
  tx(49.8,y,c("KYNU","Microglial set","PVM set","Endothelial","Mural","Vascular set")[i],10.3,co,0,2)
  ln(f(t$lo[i]),y,f(t$hi[i]),y,co,2.1);dot(f(t$mean[i]),y,co,1.09);tx(98.6,y,pp(t$q[i]),10.3,ink,1)
 }
 tx(79,2.44,"Mean Δ log₂ expression (95% CI)",10.4,ink,.5,2)
}
figOut(Figs,"Figure_1_Spatial",figA)


# ----- 17  f2 -----

figB<-function(){
 a<-outRead(13);b<-outRead(14);d<-outRead(18);u<-outRead(21);f<-outRead(26)
 banks<-c("M","R","VA","RS");la<-c("MSSM","RADC","VA","RS");pal<-c(teal,blue,rust,purple)
 for(j in 1:2){
  x<-(j-1)*50
  mark(x+1,97.6,letters[j],if(j==1)"Frozen nuclei" else "Fresh cells")
  ii<-2*j+(-1:0)
  for(i in 1:2){v<-ii[i];key9(x+22+(i-1)*14,97.6,sprintf("%s  (%d)",la[v],b$n[v]),pal[v])}
  X<-xx(x+8,x+47,0,100);Y<-xx(72,94,0,100)
  for(z in seq(0,100,25)){
   lc<-if(z==50)muted else faint;lt<-if(z==50)2 else 1
   ln(X(z),72,X(z),94,lc,1,lt);ln(X(0),Y(z),X(100),Y(z),lc,1,lt)
   tx(X(z),70.4,z,10,muted);tx(x+7,Y(z),z,10,muted,1)
  }
  ln(X(0),Y(0),X(100),Y(100),ink,1.4)
  for(i in ii){t<-subset(a,bank==banks[i]);pt(X(t$Mic_RNA),Y(t$Mic_UMI),alpha1(pal[i],.69),.94)}
  tx(x+9,91.9,"Microglial KYNU (%)",10.6,ink,0,2)
  tx(x+27,67.9,"Microglial share of total RNA counts (%)",11,ink,.5,2)
  tx(x+46,73.7,"Below diagonal   ·   PVM CPM higher",10,muted,1)
 }
 lineH(65.8);ln(50,65.8,50,99,faint2)
 mark(1,63.1,"c","Contribution under two denominators")
 mark(51.3,63.1,"d","Captured KYNU by cell state")
 key9(2,59.7,"Observed   ·   95% CI",teal);key9(26,59.7,"Equal RNA",rust)
 cl<-c(teal,"#5EA6AD",blue,purple,amber,rust);st<-c("Homeo","Adapt","ADAM","Prolif","exAM","PVM")
 for(i in 1:6)key9(c(52,68,84)[1+(i-1)%%3],60.1-2.6*((i-1)%/%3),st[i],cl[i])
 X<-xx(9,47,30,100);Y<-xx(59,98,0,100)
 for(t in seq(30,100,10)){
  ln(X(t),39,X(t),57,if(t==50)ink else faint,1,if(t==50)2 else 1);tx(X(t),37.5,t,10,muted)
 }
 for(i in 1:4){
  y<-54-(i-1)*4.35
  tx(1,y,la[i],11,ink,0,2);tx(51.3,y,la[i],11,ink,0,2)
  ln(X(b$equalRNA[i]),y,X(b$mean[i]),y,faint2,3);dot(X(b$equalRNA[i]),y,rust,1.16)
  ln(X(b$lo[i]),y,X(b$hi[i]),y,teal,2.1);dot(X(b$mean[i]),y,teal,1.29)
  tx(X(b$equalRNA[i])-1.35,y,fmt1(b$equalRNA[i]),10.6,rust,1,2)
  tx(X(b$hi[i])+1,y,fmt1(b$mean[i]),10.6,teal,0,2)
  t<-subset(d,bank==banks[i]);s<-t$mean_KYNU[match(st,t$state)];cum<-c(0,cumsum(s))
  for(k in 1:6){pos<-Y(mean(cum[k+0:1]));boxg(pos,y,.39*s[k],3.1,cl[k]);if(s[k]>12)tx(pos,y,fmt1(s[k]),10.1,"white",.5,2)}
 }
 for(k in seq(0,100,25))tx(Y(k),37.5,k,10,muted)
 tx(27,34.9,"Mean microglial share of KYNU (%)",11,ink,.5,2)
 tx(78,34.9,"Mean share of KYNU (%)",11,ink,.5,2)
 lineH(32.6);ln(50,32.6,50,65.8,faint2);ln(50,1,50,32.6,faint2)
 mark(1,30.1,"e","Transfer to held-out sources")
 mark(51.3,30.1,"f","Plaque model sensitivity")
 nt(1,27.1,"MSSM reference   ·   one point per donor");nt(51.3,27.1,"Model estimates only   ·   10 paired tissue donors")
 X<-xx(7,30,0,100);Y<-xx(6.5,24.3,0,100)
 for(z in seq(0,100,25)){
  ln(X(z),Y(0),X(z),Y(100));ln(X(0),Y(z),X(100),Y(z));tx(X(z),4.9,z,10,muted);tx(6,Y(z),z,10,muted,1)
 }
 ln(X(0),Y(0),X(100),Y(100),ink,1.25)
 for(i in 2:4){
  t<-subset(u,bank==banks[i]);pt(X(t$observed),Y(t$pMic),alpha1(pal[i],.7),.92)
  y<-20.4-(i-2)*5.2;key9(33,y,la[i],pal[i]);tx(48.8,y,paste0(fmt1(mean(abs(t$pMic-t$observed)))," pp"),10.6,ink,1,2)
  nt(33,y-2.15,sprintf("ρ = %.2f",cor(t$pMic,t$observed,method="spearman")))
 }
 tx(48.8,24.1,"Mean abs. error",10.4,ink,1,2)
 tx(7.7,22.9,"Fitted (%)",10.3,ink,0,2)
 tx(7,2,"Observed microglial share of KYNU (%)",10.7,ink,0,2)
 X<-xx(69.2,93.2,0,100)
 for(t in seq(0,100,25)){
  ln(X(t),6.3,X(t),25,if(t==50)ink else faint,1,if(t==50)2 else 1);tx(X(t),4.9,t,10,muted)
 }
 a1<-c(banks,"drop_TMEM119","drop_P2RY12","all20")
 for(i in 1:7){
  t<-f$coreMean[match(a1[i],f$model)];y<-23.8-(i-1)*2.7;c1<-c(pal,rep(muted,3))[i]
  tx(51.3,y,c(la,"Omit TMEM119","Omit P2RY12","All 20 markers")[i],10.5,ink,0)
  ln(X(50),y,X(t),y,c1,2.5);dot(X(t),y,c1,1.04);tx(99,y,fmt1(t),10.5,c1,1,2)
 }
 tx(76,2,"Fitted microglial share in plaque cores (%)",10.7,ink,.5,2)
}
figOut(Figs,"Figure_2_CellType",figB)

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
 stopifnot(length(ids)==39,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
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
 stopifnot(all(file.copy(file.path(Figs,c("Figure_1_Spatial.png","Figure_2_CellType.png")),
                     file.path(medias,c("image1.png","image2.png")))))
 mem<-list.files(tmpd,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
 zip_files(file.path(out,"Report","AD9_Stage5_0_9_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_9_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_9_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 39 tables. Results written to ",out)
 invisible(out)
}
  main()
})
