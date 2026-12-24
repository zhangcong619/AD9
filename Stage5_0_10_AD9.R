# AD9  |  R source only  |  A10
# Local input directory: AD9_Stage5_0_10/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_10.zip
# Archive SHA-256: d7d046f2cfb70f7dc510aed5896a7300150598c6aeada3c3933d09686e8f2edd
# Original R SHA-256: 03a0e9eb52f4fe26573c961f152f572cf85c54fe115830cbe0129c47ee6fc171
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9  |  Stage 5.0.10  |  Human AD: KYNU, plaque distance and vascular proximity
# source("E:/AD9/Stage5_0_10_AD9.R", encoding="UTF-8")
# Default mode: R >= 4.3, standard library and graphics, offline, no installation necessary.
# Set AD9_5010_MODE=full for upstream reads, requiring RANN, Matrix and the Python reader in Inputs.
# AD9_5010_RAW sets the cache and AD9_PYTHON the interpreter. AD9_ROOT overrides E:/AD9/.
# Full mode uses the same archived Stage 5.0.9 LCM extract for the secondary tissue analysis.
# Cell identities and plaque distances are never imputed from a different experiment.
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
 proj<-file.path(root,"AD9_Stage5_0_10")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="8fc309b4eea74f0d2c73c6c1b5d34d7d")
    stop("Input index differs from the frozen release: ", local_index, call.=FALSE)

 mf<-read.csv(file.path(I,"MD5.csv"))
 stopifnot(all(grepl("^[A-Za-z0-9_]+[.](csv|zip|rds|csv[.]gz|tsv[.]gz|py)$",mf$file)),!anyDuplicated(mf$file))
 bad<-which(is.na(match(mf$md5,unname(tools::md5sum(file.path(I,mf$file))))))
 if(length(bad)||!identical(mf$md5,unname(tools::md5sum(file.path(I,mf$file)))))stop("Inputs changed. Use a fresh output root.")
 out<-file.path(proj,"Rebuild",format(Sys.time(),"%Y%m%d_%H%M%S"))
 while(dir.exists(out))out<-paste0(out,"_1")
 for(n in c("Results","Figures","Report","Audit"))dir.create(file.path(out,n),recursive=TRUE)
 O<-file.path(out,"Results");Figs<-file.path(out,"Figures");audit<-file.path(out,"Audit")


 cache<-file.path(out,"Derived")


# ----- 01  base -----
join<-function(xs){z<-do.call(rbind,unname(xs));rownames(z)<-NULL;z}
many<-function(x,f)join(lapply(x,f))
rd<-function(x,dr=I)read.csv(file.path(dr,x),check.names=FALSE,stringsAsFactors=FALSE)
put<-function(x,n,d=O)write.csv(x,file.path(d,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
pn<-function(n,z){put(z,n);invisible(z)}
outRead<-function(i){p<-list.files(O,sprintf("^%02d_",i),full.names=TRUE);stopifnot(length(p)==1);read.csv(p,check.names=FALSE)}
paired<-function(x){
 x<-x[is.finite(x)];n<-length(x);stopifnot(n>=2,n<=15)
 a<-mean(x);h<-qt(.975,n-1)*sd(x)/sqrt(n)
 v<-Reduce(function(z,b)c(z+b,z-b),x,init=0)
 data.frame(n=n,plus=sum(x>1e-9),mean=a,median=median(x),lo=a-h,hi=a+h,
  loo_min=min((sum(x)-x)/(n-1)),loo_max=max((sum(x)-x)/(n-1)),p=mean(abs(v)>=abs(sum(x))-1e-9))
}
# Small two-coordinate kNN. Reference points always come from the same tissue section.
dist1<-function(q,p){
 q<-as.matrix(q);p<-as.matrix(p)
 if(!nrow(p))return(rep(NA_real_,nrow(q)))
 if(requireNamespace("RANN",quietly=TRUE))return(RANN::nn2(p,q,k=1,eps=0)$nn.dists[,1])
 vapply(seq_len(nrow(q)),function(i)sqrt(min((q[i,1]-p[,1])^2+(q[i,2]-p[,2])^2)),numeric(1))
}
ord<-function(z)sort(unique(z),method="radix")
whichBand<-function(x,u,v)ifelse(x<=u,"near",ifelse(x>v,"far","middle"))
bands<-c("near","middle","far")
# Regression on continuous or binary endpoints. The primary coefficient is the adjusted difference
# between near and far, retaining a distinct middle category. Inference is across donors.
fit2<-function(P,V,Y,extra=NULL,block=NULL){
 xx<-cbind(p=1*(P=="near"),pm=1*(P=="middle"),v=1*(V=="near"),vm=1*(V=="middle"),extra)
 y<-as.matrix(Y)
 if(!is.null(block)){
  submean<-function(m){
   id<-match(block,unique(block));s<-rowsum(m,id,reorder=FALSE)/tabulate(id);m-s[id,,drop=FALSE]
  }
  xx<-submean(xx);y<-submean(y)
 }else xx<-cbind(xx,intercept=1)
 b<-as.matrix(lm.fit(xx,y)$coefficients)
 stopifnot(!anyNA(b[1:4,]))
 data.frame(marker=colnames(y),plaque=b[1,],vessel=b[3,],p_raw=colMeans(Y[P=="near",,drop=FALSE])-colMeans(Y[P=="far",,drop=FALSE]),
            v_raw=colMeans(Y[V=="near",,drop=FALSE])-colMeans(Y[V=="far",,drop=FALSE]))
}
sumfit<-function(z){
 g<-split(z,paste(z$spec,z$marker))
 a<-many(g,function(d)many(c("plaque","vessel"),function(x){
  cbind(data.frame(spec=d$spec[1],marker=d$marker[1],axis=x,raw=mean(d[[if(x=="plaque")"p_raw"else"v_raw"]])),paired(d[[x]]))
 }))
 a$q<-ave(a$p,a$spec,FUN=function(v)p.adjust(v,"BH"));a
}
counts2<-function(id,P,V,Y){
 many(bands,function(p)many(bands,function(v){
  i<-P==p & V==v
  z<-data.frame(donor=id,p=p,v=v,n=sum(i))
  cbind(z,as.data.frame(as.list(colMeans(Y[i,,drop=FALSE]))))
 }))
}



# ----- 02  hdread -----
readSmallHD<-function(f){
 stopifnot(unname(tools::md5sum(f))=="77c78a2ff3fdab7e42d1ad42966f726d")
 # XDR v3 stream, exact archived checksum only. Discard the unused 10,000 x 96,409 scaled values.
 # Preserve counts, metadata, symbol references and all cell names. No changes to the original file.
 a<-xzfile(f,"rb");tmp<-tempfile();b<-file(tmp,"wb")
 on.exit({try(close(a),silent=TRUE);try(close(b),silent=TRUE);unlink(tmp)})
 cp<-function(n,keep=TRUE){
  while(n>0){m<-min(n,4000000);q<-readBin(a,"raw",m);stopifnot(length(q)==m)
   if(keep)writeBin(q,b)
   n<-n-m}
 }
 zero<-function() writeBin(0L,b,endian="big")
 fetchInt<-function()readBin(a,integer(),1,endian="big")
 cp(232253198);nm<-readBin(a,"raw",10);stopifnot(rawToChar(nm)=="scale.data");writeBin(nm,b)
 cp(4);stopifnot(fetchInt()==964090000L);zero();cp(964090000*8,FALSE)
 cp(27);stopifnot(fetchInt()==10000L);zero()
 cp(40);stopifnot(fetchInt()==10000L);zero()
 cp(134128-75,FALSE)
 repeat{q<-readBin(a,"raw",4000000);if(!length(q))break;writeBin(q,b)}
 close(a);close(b);readRDS(tmp)
}


# ----- 03  exhd -----
hdextract<-function(a){
 ii<-attr(a,"images");d<-attr(a,"meta.data");x<-attr(attr(a,"assays")[["RNA"]],"counts")
 stopifnot(identical(dim(x),c(18085L,96409L)),identical(colnames(x),rownames(d)),!anyDuplicated(rownames(d)))
 co<-do.call(rbind,lapply(names(ii),function(k){
  obj<-attr(ii[[k]],"boundaries")[["centroids"]];z<-attr(obj,"coords")
  data.frame(id=attr(obj,"cells"),fov=k,x=z[,1],y=z[,2])
 }))
 co<-co[co$fov%in%unique(as.character(d$orig.ident)),];stopifnot(nrow(co)==nrow(d),!anyDuplicated(co$id),setequal(co$id,rownames(d)))
 b<-co[match(paste(d$orig.ident,rownames(d)),paste(co$fov,co$id)),]
 g<-c("KYNU","HAAO","KMO","AFMID","QPRT","NAMPT","NADSYN1","TMEM119","P2RY12","CD163","MRC1","PECAM1","CLDN5","APOE")
 n<-data.frame(id=rownames(d),sample=d$Sample_id,fov=d$orig.ident,region=d$Region,dx=d$Clinical_Brain_Diagnosis_Short,
  type=d$Final_celltype,subtype=d$Idents_with_mg_clusters,x=b$x,y=b$y,total=Matrix::colSums(x),nFeat=d$nFeature_RNA)
 for(g1 in g)n[[g1]]<-if(g1%in%rownames(x))as.numeric(x[g1,])else NA_real_
 stopifnot(all(as.character(b$fov)==as.character(n$fov),na.rm=TRUE),all(n$total==d$nCount_RNA),all(n$KYNU>=0))
 print(table(n$dx,is.na(n$x)))
 n
}


# ----- 04  mask -----
# Spatial image processing. Rows follow stored TIFF y and columns follow x. Retain a one-block margin.
rasterToCells<-function(dd,savefile){
 d<-read.csv(file.path(dd,"CODEX.csv.gz"),check.names=FALSE)
 im<-read.csv(file.path(dd,"ImageInfo.csv"))
 files<-file.path(dd,paste0(im$sample,"_",im$channel,".bin"))
 stopifnot(all(unname(tools::md5sum(files))==im$md5))
 keys<-c("3155","2997","3196","3280")
 ans<-list()
 for(i in 1:4){
  k<-keys[i];h<-im[im$sample==k,];nx<-h$nx[1];ny<-h$ny[1];N<-nx*ny
  stopifnot(all(h$nx==nx&h$ny==ny))
  loadBin<-function(channel)as.integer(readBin(file.path(dd,paste0(k,"_",channel,".bin")),"raw",N))
  c1<-loadBin("CD31");c2<-loadBin("Claudin");ia<-loadBin("IBA1")
  px<-h$um_px[1];don<-paste0("AD-",i);t<-d[d$donor==don,]
  xi<-floor(t$x/8);yi<-floor(t$y/8);stopifnot(all(xi>=0&xi<nx&yi>=0&yi<ny))
  t$image<-k;t$umx<-t$x*px;t$umy<-t$y*px
  loc<-1+xi+nx*yi;t$CD31_img<-c1[loc];t$CLDN5_img<-c2[loc];t$IBA_img<-ia[loc]
  t$shift_img<-ia[1+((xi+25)%%nx)+nx*yi]
  qa<-list();xy<-NULL
  for(s in c("joint975","joint95","joint99","cldn","cd31","unfiltered")){
   p<-switch(s,joint95=.95,joint99=.99,.975)
   q1<-unname(quantile(c1,p));q2<-unname(quantile(c2,p))
   z<-if(s=="cldn")c2>=q2 else if(s=="cd31")c1>=q1 else (c1>=q1 & c2>=q2)
   r<-which(z);r<-r[r>nx&r<=N-nx&((r-1L)%%nx)>0&((r-1L)%%nx)<nx-1]
   if(s!="unfiltered"){
    v<-integer(length(r))
    for(j in c(-nx-1L,-nx,1L-nx,-1L,0L,1L,nx-1L,nx,nx+1L))v<-v+z[r+j]
    r<-r[v>=3L]
   }
   points<-cbind(x=((r-1L)%%nx+.5)*8,y=((r-1L)%/%nx+.5)*8)
   vv<-RANN::nn2(points,as.matrix(t[c("x","y")]),k=1,eps=0)$nn.dists[,1]*px
   t[[s]]<-vv
   if(s=="joint975")xy<-as.integer(r)
   qa[[s]]<-data.frame(donor=don,field=k,mask=s,um_px=px,nx=nx,ny=ny,q=p,t31=q1,t5=q2,
     grid_points=length(r),pct=100*length(r)/N,median_distance=median(vv),rho_IBA1=cor(t$IBA1,t$IBA_img,method="spearman"),
     shifted_rho=cor(t$IBA1,t$shift_img,method="spearman"),median_here=median(t$IBA_img),median_shift=median(t$shift_img))
  }
  ans[[i]]<-list(cells=t,qa=do.call(rbind,qa),mask=xy)
  message("Matched ",don," to ",k,". Median distance ",round(median(t$joint975),2))
 }
 saveRDS(ans,savefile,compress="gzip",version=3)
}


# ----- 05  upstream -----
mode10<-Sys.getenv("AD9_5010_MODE","offline")
stopifnot(mode10%in%c("offline","full"))
if(mode10=="full"){
 if(!requireNamespace("RANN",quietly=TRUE)||!requireNamespace("Matrix",quietly=TRUE))stop("Install RANN and Matrix for full mode")
 rawdir<-Sys.getenv("AD9_5010_RAW",file.path(proj,"RawCache"))
 dir.create(rawdir,recursive=TRUE,showWarnings=FALSE)
 dir.create(cache,recursive=TRUE,showWarnings=FALSE)
 py<-Sys.getenv("AD9_PYTHON","python")
 rc<-system2(py,shQuote(c(file.path(I,"decode.py"),I,rawdir,cache)))
 if(rc!=0)stop("Raw file verification or decoding failed")
 rasterToCells(cache,file.path(cache,"Raster.rds"))
 message("Reading the sparse expression matrix from the pinned HD file")
 hd0<-hdextract(readSmallHD(file.path(rawdir,"Human_VisiumHD_compressed_v1.RDS")))
 # Match serialization of released inputs and retain gene panels without rounding counts.
 write.csv(hd0,gzfile10<-file.path(cache,"HD.csv"),row.names=FALSE,na="")
 checks<-lapply(c("HD.csv.gz","MER.csv.gz","MERflow.csv","MERgenes.csv","Raster.rds","SEA_gene.csv","xen.csv","ImageInfo.csv"),function(f){
  if(f=="Raster.rds"){
    a<-readRDS(file.path(cache,f));b<-readRDS(file.path(I,f))
  }else{
    a<-if(f=="HD.csv.gz")read.csv(gzfile10)else rd(f,if(f%in%c("SEA_gene.csv","xen.csv"))rawdir else cache)
    b<-rd(f)
  }
  data.frame(file=f,match=isTRUE(all.equal(a,b,tolerance=1e-7)))
 })
 chk<-join(checks);put(chk,"Upstream",audit);print(chk);stopifnot(all(chk$match))
 # Raw-derived tables and masks passed equivalence checks. Use them for analysis.
 file.copy(file.path(rawdir,c("SEA_gene.csv","xen.csv")),cache,overwrite=TRUE)
 con10<-gzfile(file.path(cache,"HD.csv.gz"),"wt");write.csv(hd0,con10,row.names=FALSE,na="");close(con10)
 file.copy(file.path(I,"LCM_counts.csv"),cache,overwrite=TRUE)
 rm(hd0);gc()
}
D10<-if(mode10=="full")cache else I


# ----- 06  hd -----
# The expression RDS contains a count matrix and labelled centroids, without linked plaque distances.
if(!exists("D10"))D10<-I
hd<-rd("HD.csv.gz",D10);stopifnot(nrow(hd)==96409,!anyDuplicated(hd$id))
me<-rd("MER.csv.gz",D10);mf<-rd("MERflow.csv",D10)
stopifnot(sum(mf$n)==681854,nrow(me)==62808,!anyDuplicated(me$id))
cr<-readRDS(file.path(D10,"Raster.rds"))
panels<-list(VisiumHD=names(hd)[vapply(hd,function(x)!all(is.na(x)),logical(1))],MERFISH=rd("MERgenes.csv",D10)$symbol,
 PsychAD_Xenium=rd("xen.csv",D10)$marker,SEA_CaH_Xenium=rd("SEA_gene.csv",D10)$gene_symbol,
 CODEX_Fig7=c("AIF1","TMEM119","CD74","CD14","CD163","CD68","ITGAM","ITGAX","HLA-DR","PTPRC"))
genes<-c("KYNU","HAAO","KMO","AFMID","QPRT","NAMPT","NADSYN1","TMEM119","P2RY12","CD163","MRC1","PECAM1","CLDN5","APOE")
coverage<-many(names(panels),function(s){
 data.frame(source=s,feature=genes,measured=genes%in%panels[[s]])
})
pn("01_Panel_check",coverage)
hx<-hd[hd$dx=="AD",]
stopifnot(nrow(hx)==29645,all(hx$KYNU%in%0:1),sum(hx$KYNU)==8)
pn("02_HD_diagnoses",many(split(hd,hd$dx),function(u)data.frame(dx=u$dx[1],blocks=length(unique(u$sample)),n=nrow(u),KYNU=sum(u$KYNU),det=sum(u$KYNU>0),Mic=sum(u$type=="Microglia"),Mic_det=sum(u$type=="Microglia"&u$KYNU>0))))
pn("03_HD_cell_types",many(split(hx,hx$type),function(u){
 k<-sum(u$KYNU>0);n<-nrow(u)
 data.frame(type=u$type[1],n=n,library=sum(u$total),medianUMI=median(u$total),positive=k,pct=k*100/n,UMI=sum(u$KYNU),APOE=sum(u$APOE>0),TMEM119=sum(u$TMEM119>0),CD163=sum(u$CD163>0))
}))
hdq<-many(split(hx,paste(hx$sample,hx$fov)),function(d){
 v<-d$type%in%c("Pericytes","Endothelial cells","SMC");e<-d$type=="Endothelial cells";coords<-d[c("x","y")]
 d$Dv<-dist1(coords,coords[v,]);d$De<-dist1(coords,coords[e,])
 d$relative<-NA_real_
 for(k in unique(d$type)){
  z<-d$type==k
  if(sum(z)>=2&&all(is.finite(d$Dv[z])))d$relative[z]<-100*(rank(d$Dv[z])-.5)/sum(z)
 }
 d
})
pn("04_HD_AD_cells",hdq)
pn("05_HD_KYNU_positive",subset(hdq,KYNU>0))
pn("06_HD_by_section",many(split(hdq,hdq$sample),function(d){
 k<-d$type=="Microglia"
 data.frame(sample=d$sample[1],fov=d$fov[1],region=d$region[1],n=nrow(d),pos=sum(d$KYNU>0),mic=sum(k),mic_pos=sum(d$KYNU[k]>0),
  CAM=sum(d$type=="CAM"),end=sum(d$type=="Endothelial cells"),all_vascular=sum(d$type%in%c("Pericytes","Endothelial cells","SMC")),medDv=median(d$Dv[k]))
}))
pn("07_HD_target_coverage",many(genes,function(g)many(c("AD","AD_Mic"),function(h){
 a<-if(h=="AD")hx else hx[hx$type=="Microglia",];f<-a[[g]];data.frame(group=h,gene=g,measured=!all(is.na(f)),n=nrow(a),positive=sum(f>0),UMI=sum(f))
})))
print(subset(hdq,KYNU>0,select=c(id,sample,type,total,Dv,relative)))



# ----- 07  cod -----
# Protein-only measurements. No labels assigned by distance.
cuts10<-function(v){
 u<-log1p(v);br<-seq(min(u),max(u),length.out=257)
 h<-hist(u,br,plot=FALSE);s<-cumsum(h$counts*h$mids);n<-cumsum(h$counts)
 i<-which(n>0&n<length(u))
 q<-n[i]*(length(u)-n[i])*(s[i]/n[i]-(sum(h$counts*h$mids)-s[i])/(length(u)-n[i]))^2
 expm1(br[1+i[which.max(q)]])
}
pc<-join(lapply(cr,function(k)k$cells))
stopifnot(nrow(pc)==26275,!anyDuplicated(pc$id))
pc<-many(split(pc,paste(pc$donor,pc$region)),function(d){
 d$cutT<-cuts10(d$TMEM119);d$cutC<-cuts10(d$CD163);d$Tpos<-d$TMEM119>d$cutT;d$Cpos<-d$CD163>d$cutC
 d$P<-whichBand(d$dp,20,50);d$V<-whichBand(d$joint975,10,25);d
})
pg<-subset(pc,region=="GM")
Ypc<-function(d)100*cbind(TMEM119=as.numeric(d$Tpos),CD163=as.numeric(d$Cpos))
pn("08_Image_QC",join(lapply(cr,function(k)k$qa)))
pn("09_CODEX_cells",pc)
pn("10_CODEX_cross",many(split(pg,pg$donor),function(d)counts2(d$donor[1],d$P,d$V,Ypc(d))))
pn("11_CODEX_geometry",many(split(pc,paste(pc$donor,pc$region)),function(d){
 x<-d$joint975;u<-d$P=="near";v<-d$P=="far"
 data.frame(donor=d$donor[1],region=d$region[1],n=nrow(d),nearP=sum(u),farP=sum(v),nearV=sum(x<=10),farV=sum(x>25),
 rho=cor(d$dp,x,method="spearman"),medianV_Pnear=median(x[u]),medianV_Pfar=median(x[v]),Vnear_Pnear=mean(x[u]<=10)*100,Vnear_Pfar=mean(x[v]<=10)*100)
}))
cspec<-c("primary","joint95","joint99","cldn","cd31","unfiltered","V5_20","V15_30","P10_50","P30_50","one","block500","white","intensity","fourstates")
cb<-many(cspec,function(k)many(split(pc,pc$donor),function(t){
 d<-t[t$region==if(k=="white")"WM"else"GM",]
 if(k=="one")d<-subset(d,centroids==1)
 p<-whichBand(d$dp,switch(k,P10_50=10,P30_50=30,20),50)
 y<-Ypc(d)
 if(k=="fourstates")y<-100*cbind(Tonly=d$Tpos&!d$Cpos,Conly=d$Cpos&!d$Tpos,dual=d$Cpos&d$Tpos,low=!d$Cpos&!d$Tpos)
 if(k=="intensity")y<-log2(1+as.matrix(d[c("TMEM119","CD163")]))
 dist<-if(k%in%c("joint95","joint99","cldn","cd31","unfiltered"))d[[k]] else d$joint975
 v<-whichBand(dist,switch(k,V5_20=5,V15_30=15,10),switch(k,V5_20=20,V15_30=30,25))
 block<-if(k=="block500")paste(floor(d$umx/500),floor(d$umy/500)) else NULL
 cbind(data.frame(spec=k,donor=d$donor[1],cells=nrow(d)),fit2(p,v,y,block=block))
}))
pn("12_CODEX_effects_donor",cb)
cstat<-sumfit(cb)
pn("13_CODEX_primary",subset(cstat,spec=="primary"))
pn("14_CODEX_robustness",cstat)
# Paired within-vessel and within-plaque strata as an additive-model check.
strat<-function(d,Y){
 many(c("plaque","vessel"),function(j){
  a<-if(j=="plaque")d$P else d$V;b<-if(j=="plaque")d$V else d$P
  many(bands,function(k){
   n<-a=="near"&b==k;f<-a=="far"&b==k
   data.frame(donor=d$donor[1],axis=j,held=k,nNear=sum(n),nFar=sum(f),marker=colnames(Y),
       change=colMeans(Y[n,,drop=FALSE])-colMeans(Y[f,,drop=FALSE]))
  })
 })
}
pn("15_CODEX_stratified",many(split(pg,pg$donor),function(d)strat(d,Ypc(d))))
print(subset(cstat,spec=="primary"))



# ----- 08  mer -----
# The portal's X matrix is transformed. Positive signal is scored as X>0.
# Within-section vascular-cell proximity is a rank-based proxy, not vessel edge distance.
mic10<-many(split(me,me$sample),function(t){
 u<-t[t$type=="Mic",];coord<-t[c("x","y")];q<-u[c("x","y")]
 u$donor<-u$sample
 u$end<-dist1(q,coord[t$type=="End",]);u$per<-dist1(q,coord[t$type=="Per",])
 u$both<-pmin(u$end,u$per)
 u$P<-ifelse(u$band%in%c("10","20"),"near",ifelse(u$band==">50","far","middle"))
 u$V<-whichBand(u$both,quantile(u$both,.25),quantile(u$both,.75))
 u
})
stopifnot(nrow(mic10)==30517,length(unique(mic10$sample))==7)
ym<-function(d)100*(as.matrix(d[c("TMEM119","CD163","P2RY12","APOE")])>0)
pn("16_MERFISH_coverage",mf)
pn("17_MERFISH_microglia",mic10)
pn("18_MERFISH_cross",many(split(mic10,mic10$sample),function(d)counts2(d$sample[1],d$P,d$V,ym(d))))
pn("19_MERFISH_geometry",many(split(mic10,mic10$sample),function(d){
 x<-d$both;u<-d$P=="near";v<-d$P=="far"
 data.frame(donor=d$sample[1],n=nrow(d),nearP=sum(u),farP=sum(v),q25=quantile(x,.25),q75=quantile(x,.75),
 rho=cor(match(d$band,c("10","20","30","40","50",">50")),x,method="spearman"),medianV_Pnear=median(x[u]),medianV_Pfar=median(x[v]),Vnear_Pnear=mean(d$V[u]=="near")*100,Vnear_Pfar=mean(d$V[v]=="near")*100)
}))
mspec<-c("primary","raw","end","per","P10","P50","thirds","tau","block500","X")
mb<-many(mspec,function(k)many(split(mic10,mic10$sample),function(d){
 y<-ym(d);p<-d$P;v<-d$V
 if(k=="X")y<-as.matrix(d[colnames(y)])
 if(k%in%c("end","per","thirds")){
  x<-d[[if(k=="thirds")"both"else k]];pr<-if(k=="thirds")1/3 else .25;v<-whichBand(x,quantile(x,pr),quantile(x,1-pr))
 }
 if(k=="P10")p<-ifelse(d$band=="10","near",ifelse(d$band==">50","far","middle"))
 if(k=="P50")p<-ifelse(d$band==">50","far","near")
 ex<-cbind(depth=log2(d$n),size=log2(d$vol))
 if(k=="raw")ex<-NULL
 if(k=="tau")ex<-cbind(ex,model.matrix(~tau,d)[,-1,drop=FALSE])
 block<-if(k=="block500")paste(floor(d$x/500),floor(d$y/500))else NULL
 z<-if(k!="P50")fit2(p,v,y,ex,block)else{
  b<-lm.fit(cbind(p=1*(p=="near"),v=1*(v=="near"),vm=1*(v=="middle"),ex,intercept=1),y)$coefficients
  data.frame(marker=colnames(y),plaque=b[1,],vessel=b[2,],p_raw=colMeans(y[p=="near",])-colMeans(y[p=="far",]),
   v_raw=colMeans(y[v=="near",])-colMeans(y[v=="far",]))
 }
 cbind(data.frame(spec=k,donor=d$sample[1],cells=nrow(d)),z)
}))
pn("20_MERFISH_effects_donor",mb)
mstat<-sumfit(mb)
pn("21_MERFISH_primary",subset(mstat,spec=="primary"))
pn("22_MERFISH_robustness",mstat)
pn("23_MERFISH_stratified",many(split(mic10,mic10$sample),function(d)strat(d,ym(d))))
print(subset(mstat,spec=="primary"))



# ----- 09  other -----
# Recompute TMM from the original 48 biological libraries (technical references omitted).
# log ratio trim .30, abundance trim .05, upper-quartile reference, asymptotic weights.
verifyLCM<-function(lc){
  z<-read.delim(file.path(I,"Regional.tsv.gz"),row.names=1,check.names=FALSE)
  x<-as.matrix(z[lc$sample]);lib<-colSums(x)
  stopifnot(all(lib==lc$depth))
  x<-x[rowSums(x)>0,];p<-sweep(x,2,lib,"/")
  u<-apply(p,2,quantile,.75);j<-which.min(abs(u-mean(u)))
  f<-vapply(seq_len(ncol(x)),function(i){
   k<-p[,i]>0&p[,j]>0
   A<-.5*(log2(p[k,i])+log2(p[k,j]));M<-log2(p[k,i]/p[k,j])
   W<-1/(1/x[k,i]-1/lib[i]+1/x[k,j]-1/lib[j])
   keep<-function(v,a){b<-rank(v);t<-floor(length(v)*a);b>t & b<=length(v)-t}
   good<-keep(M,.30)&keep(A,.05)
   2^weighted.mean(M[good],W[good])
  },numeric(1))
  f<-f/exp(mean(log(f)));stopifnot(max(abs(f-lc$tmm))<5e-4)
  m<-rd("LCM_features.csv")
  for(g in c("KYNU",ge,gm,"C1QA","C1QB","C1QC","CSF1R","AIF1","SPI1","TREM2","TYROBP")){
   id<-m$id[m$gene==g];stopifnot(length(id)==1,all(x[id,]==lc[[g]]))
  }
  put(data.frame(sample=lc$sample,stored=lc$tmm,recalculated=f,difference=lc$tmm-f),"LCM_check",audit)
  invisible(f)
}
# GSE226901: stage 5.0.9 matched LCM extract. Model tissue enrichment conditional on expression scores.
# No patient, cell or distance is matched between different datasets.
lc<-rd("LCM_counts.csv")
ge<-c("PECAM1","CLDN5","VWF","KDR","EMCN");gm<-c("RGS5","PDGFRB","ACTA2","TAGLN","COL4A1")
verifyLCM(lc)
lc<-lc[lc$zone%in%c("A","P","PP")&lc$dx=="AD",]
stopifnot(nrow(lc)==30,all(table(lc$donor,lc$zone)==1))
lgc<-function(g)log2(1e6*as.matrix(lc[g])/(lc$depth*lc$tmm)+.5)
lc$y<-drop(lgc("KYNU"));lc$endo<-rowMeans(lgc(ge));lc$mural<-rowMeans(lgc(gm));lc$vascular<-(lc$endo+lc$mural)/2
lc$myeloid<-rowMeans(lgc(c("C1QA","C1QB","C1QC","CSF1R","AIF1","SPI1","TREM2","TYROBP")))
pn("24_LCM_rows",lc[c("donor","gsm","zone","KYNU","y","endo","mural","vascular","myeloid")])
adjs<-list(paired=NULL,vascular="vascular",endo="endo",mural="mural",vascular_myeloid=c("vascular","myeloid"))
lfit<-many(names(adjs),function(s){
 form<-reformulate(c("factor(donor)","factor(zone)",adjs[[s]]),"y")
 cf<-function(d){z<-coef(lm(form,d));k<-z["factor(zone)P"];m<-z["factor(zone)PP"];unname(c(k,m,k-m))}
 b<-cf(lc);loo<-vapply(ord(lc$donor),function(k)cf(lc[lc$donor!=k,]),numeric(3))
 se<-sqrt(9/10*rowSums((loo-rowMeans(loo))^2))
 data.frame(model=s,contrast=c("P-A","PP-A","P-PP"),estimate=b,lo=b-qt(.975,9)*se,hi=b+qt(.975,9)*se,
  loo_min=apply(loo,1,min),loo_max=apply(loo,1,max))
})
pn("25_LCM_sensitivity",lfit)
pn("26_Direct_eligibility",data.frame(source=c("VisiumHD","CODEX","MERFISH","PsychAD_Xenium","SEA_CaH_Xenium","LCM_GSE226901"),
  KYNU=c(TRUE,FALSE,FALSE,FALSE,FALSE,TRUE),unit=c("reconstructed","myeloid","Mic","gene panel","gene panel","region"),
  plaque=c("no linked distance in object","author distance","author bands","not evaluated","not evaluated","zone"),
  vessel=c("cell centre","dual-marker grid","cell centre","not evaluated","not evaluated","expression score"),
  direct_MG=FALSE,direct_PVM=FALSE,reason=c("one Mic event, no linked plaque distance or PVM stratum","no KYNU","no KYNU or PVM stratum","no KYNU","no KYNU","mixed tissue")))
# Assess CD163-high within TMEM119-high or low without using distance to label cell types.
subt<-many(c("high","low"),function(k)many(split(pg,pg$donor),function(d){
 dd<-d[d$Tpos==(k=="high"),]
 cbind(data.frame(spec=k,donor=dd$donor[1],cells=nrow(dd)),fit2(dd$P,dd$V,Ypc(dd)[,"CD163",drop=FALSE]))
}))
pn("27_CODEX_conditional_donors",subt)
s10<-sumfit(subt);s10$q<-p.adjust(s10$p,"BH")
pn("28_CODEX_conditional",s10)
# Alternative vascular references for the single observed microglial event (distance percentile).
smp<-subset(hdq,type=="Microglia"&KYNU>0);stopifnot(nrow(smp)==1)
xx0<-subset(hdq,sample==smp$sample&fov==smp$fov)
gg<-subset(xx0,type=="Microglia");vv<-list(all=c("Endothelial cells","Pericytes","SMC"),endothelium="Endothelial cells",pericyte="Pericytes",without_SMC=c("Endothelial cells","Pericytes"))
sens<-many(names(vv),function(k){
 t<-xx0[xx0$type%in%vv[[k]],];f<-dist1(gg[c("x","y")],t[c("x","y")])
 z<-gg$KYNU>0
 data.frame(id=gg$id[z],reference=k,n_ref=nrow(t),n_mic=nrow(gg),rank=rank(f)[z],pct=100*(rank(f)[z]-.5)/length(f),
  distance=f[z],median=median(f),nearest=t$id[which.min((t$x-gg$x[z])^2+(t$y-gg$y[z])^2)])
})
# Censoring diagnostic: the convex hull of reconstructed cells is an approximate sampling boundary.
# An unavailable nearer point outside the sampled section might change the event's rank.
hh<-chull(xx0$x,xx0$y);hh<-c(hh,hh[1])
aa<-xx0$x[hh];bb<-xx0$y[hh];ix<-seq_len(length(hh)-1)
fromEdge<-function(x,y){
 dx<-diff(aa);dy<-diff(bb);rx<-x-aa[ix];ry<-y-bb[ix]
 h<-pmax(0,pmin(1,(rx*dx+ry*dy)/(dx^2+dy^2)))
 min(sqrt((rx-h*dx)^2+(ry-h*dy)^2))
}
edge10<-mapply(fromEdge,gg$x,gg$y)
sens$edge_hull<-as.numeric(edge10[gg$KYNU>0]);sens$boundary_sensitive<-sens$edge_hull<sens$distance
pn("29_HD_vascular_reference",sens)
pn("30_HD_edge_check",data.frame(gg[c("id","sample","x","y","KYNU","Dv","relative")],hull=edge10,nearer_to_edge=edge10<gg$Dv))
print(sens)


# ----- 10  plots -----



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


key10<-function(x,y,a,c){pt(x+.6,y,c,1);tx(x+1.9,y,a,10.5,muted,0)}


# ----- 11  f1 -----
figA<-function(){
 d<-outRead(4);z<-outRead(5);h<-subset(d,sample=="BEB18124_Hip")
 mark(1,97.5,"a","Hippocampal section")
 tx(1,94,"Visium HD   /   BEB18124_Hip   /   2,740 cells",11,muted,0)
 key10(1,90.4,"Microglia",teal);key10(12,90.4,"Vascular cells",blue);key10(26,90.4,"Other",faint2)
 pt(35,90.4,rust,1.25,18);tx(36.4,90.4,"KYNU+",10.4,rust,0,2)
 X<-function(x)22.6+(x-8547)*.00715;Y<-function(y)68.2-(y-10110)*.00715*10.2/9.635
 pt(X(h$x),Y(h$y),"#D1DDE0",.53)
 for(k in 1:2){
  v<-if(k==1)h$type=="Microglia"else h$type%in%c("Pericytes","Endothelial cells","SMC")
  pt(X(h$x[v]),Y(h$y[v]),c(teal,blue)[k],.87)
 }
 for(i in which(h$KYNU>0)){
  x<-X(h$x[i]);y<-Y(h$y[i]);pt(x,y,"white",2.3,18);pt(x,y,rust,1.72,18)
  X1<-if(h$type[i]=="Microglia")x-6 else x+5
  ln(x,y,X1,y,rust,1)
  tx(X1+sign(X1-x)*.6,y,if(X1<x)"Microglia"else"Astrocyte",10.1,rust,if(X1<x)1 else 0,2)
 }
 ln(1,50.4,8.15,50.4,ink,2.5);tx(1,48.8,"1,000 coordinate units",9.5,muted,0)
 ln(45.8,48.8,45.8,99,faint2)
 mark(47.5,97.5,"b","All KYNU detections in AD tissue")
 tx(47.5,94,"8 of 29,645 cells   /   1 UMI per detection",11,muted,0)
 tx(48,89.9,"Cell ID",10.7,muted,0,2);tx(58,89.9,"Annotation",10.7,muted,0,2);tx(85,89.9,"Distance percentile",10.7,muted,.5,2)
 z<-z[order(-z$relative),];x0<-xx(75,95,0,100)
 for(k in 0:4){a<-x0(k*25);ln(a,55.5,a,88);tx(a,53.6,k*25,10,muted)}
 for(i in 1:8){
  a<-z[i,];y<-90.3-i*4.18
  co<-if(i==1)rust else blue;lab<-c("Excitatory Neuron"="Excitatory","Astrocytes"="Astrocyte","Microglia"="Microglia","Oligodendrocytes"="Oligodendrocyte")[a$type]
  tx(48,y,sub("TMA_(.)_ID_","\\1 / ",a$id),10.3,if(i==1)rust else muted,0)
  tx(58,y,lab,10.45,if(i==1)rust else ink,0,if(i==1)2 else 1)
  ln(x0(0),y,x0(a$relative),y,co,1.7);pt(x0(a$relative),y,co,1.15)
  tx(99,y,sprintf("%.1f",a$relative),10.4,co,1,2)
 }
 tx(47.5,50.2,"Lower values indicate closer vascular-cell centroids.",10.6,muted,0)
 lineH(47)
 mark(1,44.1,"c","The single KYNU+ microglial cell")
 tx(1,40.7,"TMA_2_ID_18709   /   ranked within 160 microglia",10.85,muted,0)
 e<-subset(h,type=="Microglia");e<-e[order(e$Dv),];r<-which(e$KYNU>0)
 X<-xx(7.5,48,1,160);yl<-ceiling(max(e$Dv)/200)*200;Y<-xx(13.1,36.3,0,yl)
 for(k in seq(0,yl,200)){ln(7.5,Y(k),48,Y(k));tx(6.2,Y(k),k,10,muted,1)}
 for(k in c(1,40,80,120,160))tx(X(k),11.1,k,10,muted)
 ln(X(r),13.1,X(r),Y(e$Dv[r]),rust,1.2,2)
 pt(X(1:160),Y(e$Dv),teal,.62);pt(X(r),Y(e$Dv[r]),rust,1.55,18)
 ln(36,Y(e$Dv[r]),X(r)-.7,Y(e$Dv[r]),rust)
 tx(35.5,Y(e$Dv[r]),"Rank 153 / 160",11,rust,1,2)
 tx(27.6,8.2,"Rank by distance to a vascular cell",11,ink,.5,2)
 tx(1,4.8,"Distance in section units   /   median 292.5",10.4,muted,0)
 tx(1,1.9,"KYNU+ cell 594.4   /   95.3rd percentile",11,rust,0,2)
 ln(51,1.5,51,45.5,faint2)
 mark(53,44.1,"d","Regional KYNU expression")
 tx(53,40.7,"Laser capture   /   10 paired AD donors",10.9,muted,0)
 l<-outRead(24);u<-xtabs(y~donor+zone,l)[,c("A","PP","P")]
 yl<-floor(min(u));yu<-ceiling(max(u));Y<-xx(13.1,36.5,yl,yu)
 for(k in pretty(c(yl,yu),5)){if(k>=yl&k<=yu){ln(59,Y(k),98,Y(k));tx(57.8,Y(k),k,10,muted,1)}}
 w<-c(63,78.2,94)
 for(i in 1:10){
   co<-if(u[i,3]>u[i,1])"#8BAFC8"else"#AFA0BB"
   curve1(w,Y(u[i,]),co,1.1);pt(w,Y(u[i,]),co,.83)
 }
 curve1(w,Y(colMeans(u)),rust,2.65);pt(w,Y(colMeans(u)),rust,1.3,18)
 for(i in 1:3)tx(w[i],10.6,c("Distant","Peri-plaque","Plaque")[i],10.9,ink,.5,2)
 tx(53,6.6,"log2(CPM + 0.5)   /   diamonds show donor means",10.2,muted,0)
 tx(53,2.4,sprintf("Plaque minus distant tissue   %+.2f",mean(u[,3]-u[,1])),11,rust,0,2)
}
figOut(Figs,"Figure_1_Location",figA)


# ----- 12  f2 -----
figB<-function(){
 cr<-readRDS(file.path(D10,"Raster.rds"))
 a<-outRead(9)
 mark(1,97.7,"a","Vascular signal and myeloid cells in grey matter")
 key10(1,94.1,"CD31 and claudin-5 grid",blue)
 key10(26,94.1,"Within 20 \u00b5m of plaque",rust);key10(51,94.1,"Other myeloid cells",teal)
 tx(99,94.1,"CODEX   /   100 \u00b5m bars",10.5,ink,1,2)
 for(i in 1:4){
  qa<-cr[[i]]$qa[1,];d<-subset(a,donor==qa$donor&region=="GM")
  # A 900 x 780 micrometre tile selected by proximal cell count, without marker thresholds.
  ii<-paste(floor(d$umx/900),floor(d$umy/780))
  keys<-sort(unique(ii));tot<-vapply(keys,function(id)sum(ii==id&d$P=="near"),numeric(1))
  xy<-do.call(rbind,strsplit(keys," "));u<-as.numeric(xy[,1])*900;v<-as.numeric(xy[,2])*780
  tot[u+900>qa$nx*qa$um_px*8|v+780>qa$ny*qa$um_px*8]<- -1
  j<-which.max(tot);x0<-u[j];y0<-v[j]
  r<-cr[[i]]$mask-1L;xx0<-(r%%qa$nx+.5)*8*qa$um_px;yy0<-(r%/%qa$nx+.5)*8*qa$um_px
  ok<-xx0>=x0&xx0<x0+900&yy0>=y0&yy0<y0+780
  l<-1+(i-1)*24.85;X<-function(x)l+(x-x0)/900*23.4;Y<-function(y)91.6-(y-y0)/900*23.4*10.2/9.635
  boxg(l+11.7,80.865,23.4,21.47,paper)
  pt(X(xx0[ok]),Y(yy0[ok]),"#6D99BE",.335,15)
  w<-d[ii==keys[j],];w<-w[order(w$P=="near"),]
  pt(X(w$umx),Y(w$umy),ifelse(w$P=="near",rust,teal),.8)
  ln(l+.8,71.1,l+3.4,71.1,ink,2.5)
  tx(l+.1,68.1,qa$donor,11.3,ink,0,2);tx(l+23.4,68.1,sprintf("IBA1  rho = %.2f",qa$rho_IBA1),10.5,muted,1)
 }
 lineH(65.4)
 mark(1,62.5,"b","CD163 by both distances")
 mark(47.5,62.5,"c","Adjusted near-minus-far differences")
 ln(46,34.6,46,64.2,faint2)
 for(j in 1:2){
   l<-if(j==1)1 else 25
   d<-outRead(c(10,18)[j])
   tx(l,58.5,c("CODEX  /  high (%)","MERFISH  /  X > 0 (%)")[j],10.9,ink,0,2)
   pal<-grDevices::colorRampPalette(c("#F0F5F6","#90CDC1","#006B63"))(101)
   for(i in 1:3){
    y<-54.5-(i-1)*5.6
    tx(l+4.4,y,c("Near","Mid","Far")[i],9.8,muted,1)
    for(k in 1:3){
     x<-l+7.45+(k-1)*5.6
     z<-mean(d$CD163[d$p==bands[i]&d$v==bands[k]])
     sc<-pmin(z/c(42,11)[j],1)
     boxg(x,y,5.35,5.4,pal[1+round(sc*100)]);tx(x,y,sprintf("%.1f",z),10.8,if(sc>.67)"white"else ink,.5,2)
     if(i==3)tx(x,39.1,c("Near","Mid","Far")[k],9.9,muted)
    }
   }
 }
 tx(1,35.65,"Rows   plaque distance      Columns   vascular distance",10.25,muted,0)
 for(j in 1:2){
  m<-if(j==1)35 else 10;D<-subset(outRead(c(12,20)[j]),spec=="primary")
  Y0<-if(j==1)58.5 else 44.1;X<-xx(66,91,-m,m)
  tx(48,Y0,c("CODEX   /   4 donors","MERFISH   /   7 donors")[j],10.8,ink,0,2)
  tx(99,Y0,"Mean (pp)",10.4,muted,1,2)
  for(t in c(-m,0,m)){ln(X(t),Y0-2.1,X(t),Y0-9.9,if(t==0)muted else faint,1,2);tx(X(t),Y0-.85,t,9.25,muted)}
  for(k in 1:4){
   gene<-if(k<3)"CD163"else"TMEM119";s<-D[D$marker==gene,if(k%%2)"plaque"else"vessel"]
   c1<-if(k%%2)rust else blue;y<-Y0-3.4-(k-1)*2.26
   tx(48,y,gene,9.7,ink,0);tx(64.8,y,if(k%%2)"Plaque"else"Vasc.",9.75,c1,1,2)
   ln(X(min(s)),y,X(max(s)),y,alpha1(c1,.48),1.9)
   pt(X(s),y+seq(-.52,.52,length.out=length(s)),alpha1(c1,.73),.71)
   pt(X(mean(s)),y,ink,1.18,18);tx(99,y,fmt(mean(s),2),10.15,c1,1,2)
  }
 }
 lineH(31.5)
 mark(1,28.7,"d","Sensitivity of the CD163 vascular contrast")
 tx(99,28.7,"Near minus far   /   percentage points",10.7,muted,1)
 for(j in 1:2){
  l<-if(j==1)1 else 51.5
  tx(l,24.9,c("CODEX   /   vascular marker grid","MERFISH   /   vascular-cell centroid")[j],11.2,ink,0,2)
  b<-subset(outRead(c(14,22)[j]),marker=="CD163"&axis=="vessel")
  id<-if(j==1)c("primary","joint95","joint99","cldn","cd31","block500")else c("primary","end","per","tau","thirds","block500")
  tt<-if(j==1)c("Both, 97.5%","Both, 95%","Both, 99%","Claudin-5","CD31","Local blocks")else c("End + Per","End only","Per only","Tau adjusted","Outer thirds","Local blocks")
  mx<-if(j==1)32 else 5
  X<-xx(l+15,l+40,0,mx)
  for(t in c(0,mx/2,mx)){ln(X(t),3.55,X(t),22.4);tx(X(t),1.72,t,9.8,muted)}
  for(k in 1:6){
   v<-b$mean[match(id[k],b$spec)];y<-24.4-k*3.18;co<-if(k==1)teal else blue
   tx(l,y,tt[k],10.3,if(k==1)teal else ink,0,if(k==1)2 else 1)
   ln(X(0),y,X(v),y,alpha1(co,.62),4);pt(X(v),y,co,.9)
   tx(l+46.9,y,fmt(v,2),10.7,co,1,2)
  }
 }
 ln(49.7,1.5,49.7,25.4,faint2)
}
figOut(Figs,"Figure_2_Proximity",figB)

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
 stopifnot(length(ids)==30,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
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
 stopifnot(all(file.copy(file.path(Figs,c("Figure_1_Location.png","Figure_2_Proximity.png")),
                     file.path(medias,c("image1.png","image2.png")))))
 mem<-list.files(tmpd,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
 zip_files(file.path(out,"Report","AD9_Stage5_0_10_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_10_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_10_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 30 tables. Results written to ",out)
 invisible(out)
}
  main()
})
