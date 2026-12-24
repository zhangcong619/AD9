# AD9  |  R source only  |  A08
# Local input directory: AD9_Stage5_0_8/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_8.zip
# Archive SHA-256: 9c166316a04b1734be0121391e7a95d52f964ab62b0bc83eb786aa5d53004e08
# Original R SHA-256: f6efbbd139bfa0f909922133ae5729d588d6db60e802233dc3dabd9bdf971161
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9  | Stage 5.0.8  |  Human AD plaque niches, KYNU, microglia and perivascular macrophages
# source("E:/AD9/Stage5_0_8_AD9.R", encoding="UTF-8")
# Standard R >= 4.3, with Cairo. Requires no network or R packages by default.
# Optional: set AD9_508_MODE=full for GEO, LIBD, Zenodo, and CELLxGENE extraction. SEA-AD uses prior summary tables.
# This mode needs edgeR, Matrix and hdf5r. AD9_508_RAW sets the download cache.
# AD9_508_MODE=external rebuilds LCM and GeoMx extracts using the six included files.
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
 proj<-file.path(root,"AD9_Stage5_0_8")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="a8de2f8c38dbe9b56fc5800728691676")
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
pan<-list(Entry=words("IDO1 IDO2 TDO2"),Kyn=words("AFMID KMO KYNU HAAO QPRT"),Salvage="NAMPT",
 PreissHandler="NAPRT",Downstream=words("NMNAT1 NMNAT2 NMNAT3 NADSYN1"),
 Other=words("ACMSD NMRK1 NMRK2 PARP1 CD38 SIRT1"),
 Recognition=words("TREM2 TYROBP FCER1G SYK ITGAM ITGB2 MERTK AXL MSR1 CD36"),
 Lysosome=words("CTSB CTSL CTSS LAMP1 LAMP2 HEXB LGMN PSAP ATP6V1A ATP6V0D1"),
 Response=words("APOE LPL GPNMB SPP1 CD9 ITGAX CLEC7A LGALS3"),
 Myeloid=words("AIF1 CSF1R C1QA C1QB C1QC CX3CR1 SPI1"),
 Homeo=words("P2RY12 P2RY13 TMEM119 SALL1 GPR34"),
 Astro=words("AQP4 SLC1A2 SLC1A3 ALDH1L1 GFAP"),
 Neuron=words("RBFOX3 SNAP25 SYP SYT1 MAP2"),
 Oligo=words("MOG MBP MAG MOBP PLP1"),Ref=words("RPLP0 TBP PPIA POLR2A YWHAZ ACTB RPL13A"))
met<-unlist(pan[1:6],use.names=FALSE);genes<-unlist(pan,use.names=FALSE)
stopifnot(!anyDuplicated(genes))
index<-c(pan$Kyn,"NAMPT");arms<-c("A","PP","P");classes<-c("Ast","Oli","Opc","Ex","In","End")
ord<-function(x)sort(unique(as.character(x)),method="radix")
join<-function(x){x<-do.call(rbind,unname(x));rownames(x)<-NULL;x}
many<-function(x,f)join(lapply(x,f))
put<-function(x,n,d=O)write.csv(x,file.path(d,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
kv<-function(x,n)put(x,n,cache)
rd<-function(n)read.csv(file.path(I,paste0(n,".csv")),check.names=FALSE,na.strings=c("NA",""),stringsAsFactors=FALSE)
z<-function(x)as.numeric(scale(x))
lg<-function(x)log2(x+.5)
sel<-function(x,v=genes){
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
# Ordinal Page-type test. Sum within-person rank(P)-rank(A), enumerate all six permutations per donor by convolution.
pageT<-function(M){
 stopifnot(ncol(M)==3,all(is.finite(M)))
 R<-t(apply(M,1,function(v)rank(v)*2));obs<-sum(R[,3]-R[,1]);dist<-1
 for(i in seq_len(nrow(R))){
   x<-R[i,];diffs<-c(x[1]-x[2],x[1]-x[3],x[2]-x[3])
   k<-c(diffs,-diffs);y<-numeric(length(dist)+8)
   for(j in k)y[seq_along(dist)+4+j]<-y[seq_along(dist)+4+j]+dist/6
   dist<-y
 }
 vals<-seq_along(dist)-1-4*nrow(M)
 data.frame(n=nrow(M),ascending=sum(apply(M,1,function(w)all(diff(w)>0))),descending=sum(apply(M,1,function(w)all(diff(w)<0))),rank_sum=obs/2,
  mean_rank_A=mean(R[,1])/2,mean_rank_PP=mean(R[,2])/2,mean_rank_P=mean(R[,3])/2,p=min(1,sum(dist[abs(vals)>=abs(obs)])))
}
between<-function(x,y){
 n<-length(x);m<-length(y);r<-mean(x)-mean(y);v<-c(x,y);s<-sum(v)
 u<-combn(length(v),m,FUN=function(i)sum(v[i]))
 data.frame(n1=n,n0=m,mean1=mean(x),mean0=mean(y),diff=r,assignments=length(u),p=mean(abs((s-u)/n-u/m)>=abs(r)-1e-10))
}
ctrl<-c("TREM2","MSR1","SPP1","APOE")
sig<-c("Kyn","Recognition","Lysosome","Response","Myeloid","Homeo","Astro","Neuron","Oligo")
# Log-scale gene set means compare the same components within data set.
usable<-function(x)all(is.finite(x))&&sd(x)>0
coverage<-function(t,study)many(sig,function(h){
 v<-pan[[h]];ok<-vapply(t[v],usable,logical(1))
 data.frame(study=study,term=h,total=length(v),used=sum(ok),pass=mean(ok)>=.7,retained=paste(v[ok],collapse="|"),missing=paste(v[!ok],collapse="|"))
})
program<-function(t){
 for(h in sig){
  v<-pan[[h]];ok<-vapply(t[v],usable,logical(1))
  t[[h]]<-if(mean(ok)>=.7)rowMeans(t[v[ok]])else NA_real_
 }
 if(usable(t$Kyn))t$Salvage_minus_Kyn<-t$NAMPT-t$Kyn else t$Salvage_minus_Kyn<-NA_real_
 t
}
Fsmall<-function(D,g="HAAO",zones=arms,f=mean){
 ids<-ord(D$donor)
 u<-vapply(zones,function(z0){
  t<-D[D$zone==z0,];q<-tapply(t[[g]],t$donor,f)
  as.numeric(q[ids])
 },numeric(length(ids)))
 rownames(u)<-ids;u[complete.cases(u),,drop=FALSE]
}
cmp<-list(P_A=c("P","A"),PP_A=c("PP","A"),P_PP=c("P","PP"))
mc<-function(v,k){p<-cmp[[k]];v[,p[1]]-v[,p[2]]}



# ----- 03  spe -----

c2ls<-paste0("c2l_",c("mic","ast","ex","in","oli","opc"))
showG<-unique(c(met,pan$Myeloid,pan$Homeo,pan$Lysosome,"TREM2","MSR1","APOE","CD163","MRC1","LYZ","GFAP","RBFOX3","MBP","SLC1A2","PECAM1","CLDN5","PPIA","TBP"))
# Read only count slots from the specified SpatialExperiment version, with a local environment.
speRead<-function(path){
 en<-new.env(parent=baseenv())
 stopifnot(identical(load(path,envir=en),"spe"))
 q<-en$spe
 ld<-function(x)attr(x,"listData")
 cc<-ld(attr(q,"colData"));rr<-attr(q,"rowRanges");gg<-ld(attr(rr,"elementMetadata"))
 aa<-ld(attr(attr(q,"assays"),"data"))
 ask<-c("key","sample_id","subject","diagnosis","array_row","array_col","sum_umi","sum_gene","expr_chrM_ratio","NDAPI","NAbeta","PAbeta","NpTau","PpTau","path_Abeta","path_pTau","path_groups","edge_spots","BayesSpace_harmony_k07",c2ls)
 stopifnot(all(ask%in%names(cc)))
 d<-as.data.frame(cc[ask],stringsAsFactors=FALSE)
 a<-aa[["counts"]];if(is.null(a))a<-aa[[1]]
 stopifnot(identical(as.integer(attr(a,"Dim")),c(27853L,38115L)),nrow(d)==38115,!anyDuplicated(d$key))
 nm<-gg$gene_name
 if(is.null(nm))nm<-gg$gene_symbol
 if(is.null(nm))nm<-gg$gene_short_name
 if(is.null(nm))stop("Gene labels unavailable")
 r<-match(showG,nm)
 i<-attr(a,"i");v<-attr(a,"x");p0<-attr(a,"p")
 stopifnot(all(v==floor(v)),min(v)>=0,tail(p0,1)==length(i))
 use<-which(i%in%(r-1));ix<-findInterval(use-1,p0)
 j<-match(i[use]+1,r)
 m<-matrix(0,nrow(d),length(r),dimnames=list(NULL,showG))
 m[cbind(ix,j)]<-v[use];m[,is.na(r)]<-NA_real_
 # Check total depth on the stored post-filter matrix.
 d$library<-diff(c(0,cumsum(v)[p0[-1]]))
 stopifnot(all(d$library>0),all(index%in%nm))
 kv(data.frame(gene=showG,row=r,entries=sapply(showG,function(g)sum(nm==g,na.rm=TRUE))),"ITC_genes")
 kv(cbind(d,m),"ITC_spots")
}


# ----- 04  ref8 -----

# Markers are chosen blind to plaque contrasts. Use only genes in both assays.
types<-c("Mic","Ast","Oli","Opc","Ex","In","End")
targets<-c(index,"NADSYN1")
exclude<-unique(c(genes,"MRC1","CD163","LYZ","PECAM1","CLDN5","CTSD","CST7","GPNMB","B2M","CD68","ITGAX","LST1","FCGR3A","P2RY12","TMEM119"))
localMarkers<-function(a,g,t,d,omit="none"){
 v<-which(d!=omit)
 m<-vapply(types,function(k)rowMeans(a[,v[t[v]==k],drop=FALSE]),numeric(nrow(a)))
 no<-g%in%exclude|grepl("^(MT-|RP[SL][0-9]|HLA-|AC[0-9]|AL[0-9]|HSP|IG[HKL]|MIR[0-9]|LINC|LOC[0-9]|FOS|JUN)",g)
 many(types,function(k){
   x<-v[t[v]==k];peak<-do.call(pmax,as.data.frame(m[,types!=k]))
   ratio<-(m[,k]+2)/(peak+2)
   good<-which(!no & rowSums(a[,x,drop=FALSE]>0)>=ceiling(.70*length(x)) & m[,k]>=20 & ratio>=2)
   rank<-order(-ratio[good],g[good],method="radix")
   take<-head(good[rank],40)
   if(length(take)<5)stop("Low marker representation ",k)
   data.frame(omit=omit,type=k,rank=seq_along(take),gene=g[take],enrich=ratio[take])
 })
}
selectRef<-function(sums,d0,g,eg,dr){
 u<-read.delim(file.path(dr,"GSE226901_counts.txt.gz"),row.names=1,check.names=FALSE)
 names0<-function(x)sub("[.].*","",x)
 id<-names0(rownames(u));b<-match(names0(eg),id)
 ok<-!is.na(b)&!is.na(g)&nzchar(g)&!duplicated(g)&!duplicated(g,fromLast=TRUE)&!names0(eg)%in%id[duplicated(id)]
 dd<-d0$path=="A+T+";n<-d0[dd,c("donor","type","n","lib")]
 a<-sweep(sums[ok,dd],2,n$lib,"/")*1e6
 mm<-many(c("none",ord(n$donor)),function(d)localMarkers(a,g[ok],n$type,n$donor,d))
 # Use disjoint marker and outcome panels. Include myeloid controls for sensitivity analyses.
 keep<-unique(c(mm$gene,targets,"TREM2","MSR1","APOE","CD163","MRC1","LYZ",pan$Myeloid,pan$Homeo))
 keep<-keep[keep%in%g[ok]]
 stopifnot(all(targets%in%keep))
 k<-match(keep,g)
 kv(mm,"Reference_markers")
 kv(cbind(n,as.data.frame(t(sums[k,dd]))),"Reference_profiles")
 kv(data.frame(gene=keep,H5=eg[k],LCM=rownames(u)[b[k]]),"Genes_mapped")
 rownames(u)[b[k]]<-keep
 kv(cbind(data.frame(sample=names(u)),as.data.frame(t(as.matrix(u[b[k],])))),"LCM_extra_raw")
}


# ----- 05  method -----

# Summary functions for small paired experiments and independent donor comparisons.
mavg<-function(x,key){z<-rowsum(x,key,reorder=TRUE);z/as.numeric(table(key)[rownames(z)])}
rate<-function(x,l)as.matrix(x)/l*1e6
nm7<-c("KYNU","HAAO","KMO","AFMID","QPRT","NAMPT","NADSYN1")
pn<-function(n,dat){put(dat,n);invisible(dat)}
simple<-function(x){
  x<-x[is.finite(x)];n<-length(x);m<-mean(x);se<-sd(x)/sqrt(n);h<-qt(.975,n-1)*se
  pos<-sum(x>1e-10);neg<-sum(x< -1e-10)
  data.frame(n=n,plus=pos,minus=neg,mean=m,median=median(x),lo=m-h,hi=m+h,p=2*pt(-abs(m/se),n-1),sign_p=if(pos+neg>0)binom.test(pos,pos+neg)$p.value else 1)
}
c0<-function(a,b)paste(a,b,sep=".")
geoSubset<-function(dir){
 r<-read.csv(file.path(dir,"Processed_count_metadata_matrix.csv"),check.names=FALSE)
 m<-rd("Reference_markers");g<-intersect(m$gene[m$type=="Mic"&m$omit=="none"],names(r))
 u<-data.frame(donor=r$subjectID,dx=ifelse(r$Diagnosis=="AD","AD","CU-AP"),zone=r$ROI_type,sample=r$sampleID)
 stopifnot(all(r$sampleID==u$sample),all(u$zone==r$ROI_type))
 kv(cbind(u[c("donor","dx","zone")],r[g]),"Geo_markers")
}
outRead<-function(i){
 s<-list.files(O,sprintf("^%02d_",i),full.names=TRUE);stopifnot(length(s)==1)
 read.csv(s,check.names=FALSE,na.strings=c("NA",""))
}


# ----- 06  cortex -----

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
 kv(g[which(code%in%genes),],"LCM_features")
 rownames(mat)<-code
 m$tmm<-edgeR::calcNormFactors(mat)
 m$filtered_eff<-colSums(mat[pass,])*edgeR::calcNormFactors(mat[pass,])
 stopifnot(!anyNA(m$zone),all(table(m$zone)==c(10,8,10,10,10)),all(sel(mat)$HAAO>0))
 kv(cbind(m,sel(mat)),"LCM_counts")
}


# ----- 07  nuc -----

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
 selectRef(sums,d0,g,eg,dr)
 kv(cbind(d0,sel(sums)),"Nuclei_counts")
 kv(cbind(d0,sel(hit)),"Nuclei_positive")
 kv(data.frame(gene=genes,ensembl=eg[match(genes,g)],rows=sapply(genes,function(q)sum(g==q))),"Nuclei_features")
}


# ----- 08  immune -----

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
# Separate microglia and perivascular macrophages in the same prefrontal donor.
iceBuild<-function(path){
 h<-hdf5r::H5File$new(path,"r");on.exit(h$close_all())
 obs<-function(n)readV(h,paste0("obs/",n))
 id<-obs("donor_id");so<-obs("Source");ty<-obs("cell_type");dx<-obs("disease")
 stopifnot(length(id)==289279,all(ty%in%c("microglial cell","perivascular macrophage")),length(unique(id))==1469)
 take<-so%in%c("M","R") & dx%in%c("Alzheimer disease","normal")
 code<-paste(so,id,sep=".");dn<-ord(code[take])
 aa<-data.frame(bank=so,donor=sprintf("D%04d",match(code,dn)),group=ifelse(dx=="normal","Control","AD"),type=ifelse(ty=="microglial cell","Mic","PVM"))
 lab<-paste(aa$donor,aa$type);keys<-ord(lab[take]);pos<-match(lab,keys)
 a<-aa[match(keys,lab),];a$n<-tabulate(pos[take],length(keys));stopifnot(nrow(unique(aa[take,]))==nrow(a))
 g<-readV(h,"raw/var/feature_name");getblock<-blk(h[["raw/X"]],length(g))
 ask<-c(index,"NADSYN1","P2RY12","TMEM119","CD163","MRC1","TREM2","MSR1","APOE","AIF1","C1QA","HEXB","CTSB","LYZ")
 i<-match(ask,g);stopifnot(!anyNA(i),!anyDuplicated(g[g%in%ask]))
 d<-matrix(0,length(keys),length(ask),dimnames=list(NULL,ask));p<-d;lib<-rep(0,length(keys))
 deps<-c(500L,1000L,2000L)
 depth<-matrix(0,length(keys),length(deps)*(1+length(ask)))
 colnames(depth)<-unlist(lapply(deps,function(k)paste0("r",k,"_",c("n",ask))))
 for(st in seq(1,length(id),by=4000)){
   en<-min(length(id),st+3999)
   use<-which(take[st:en]);if(!length(use))next
   u<-getblock(st,en)[,use,drop=FALSE]
   v<-as.matrix(Matrix::t(u[i,,drop=FALSE]));k<-pos[st:en][use]
   add<-rowsum(cbind(Matrix::colSums(u),v,v>0),k,reorder=FALSE);jj<-as.integer(rownames(add))
   lib[jj]<-lib[jj]+add[,1];d[jj,]<-d[jj,]+add[,1+seq_along(ask)]
   p[jj,]<-p[jj,]+add[,1+length(ask)+seq_along(ask)]
   total<-as.numeric(Matrix::colSums(u))
   for(jj0 in seq_along(deps)){
     nj<-deps[jj0];have<-which(total>=nj)
     if(!length(have))next
     subx<-v[have,,drop=FALSE]
     # Hypergeometric probability that at least one UMI is retained.
     vv<-phyper(0,as.numeric(subx),as.numeric(total[have]-subx),nj,lower.tail=FALSE)
     dim(vv)<-dim(subx)
     z1<-rowsum(cbind(1,vv),k[have],reorder=FALSE)
     j1<-as.integer(rownames(z1));j2<-seq_len(ncol(z1))+(jj0-1)*ncol(z1)
     depth[j1,j2]<-depth[j1,j2]+z1
   }
   if(st%%40000==1)message("Myeloid nuclei ",en)
 }
 stopifnot(all(lib>0),all(d>=p),all(p<=a$n))
 colnames(p)<-paste0("det_",ask);kv(cbind(a,lib,d,p),"Myeloid");kv(cbind(a,depth),"Rarefy")
}


# ----- 09  multi -----

# Eight Visium samples with Image serial sections but no released spot-to-plaque key.
multiBuild<-function(ar){
 f<-utils::untar(ar,tar="internal",list=TRUE)
 ids<-sub("_matrix.mtx.gz$","",grep("^GSM[0-9]+_S[12]_[A-Z]+_matrix[.]mtx[.]gz$",f,value=TRUE))
 stopifnot(length(ids)==8)
 tmp<-tempfile();dir.create(tmp);on.exit(unlink(tmp,recursive=TRUE))
 names<-as.vector(outer(ids,c("matrix.mtx.gz","features.tsv.gz","barcodes.tsv.gz"),paste,sep="_"))
 stopifnot(all(names%in%f))
 utils::untar(ar,files=names,tar="internal",exdir=tmp)
 z<-many(ids,function(j){
   fp<-function(k)file.path(tmp,paste0(j,"_",k))
   b<-readgz(fp("barcodes.tsv.gz"));g<-read.delim(fp("features.tsv.gz"),header=FALSE,quote="",comment.char="")[[2]]
   con<-gzfile(fp("matrix.mtx.gz"),"rt");on.exit(close(con))
   hdr<-readLines(con,n=3)
   stopifnot(startsWith(hdr[1],"%%MatrixMarket matrix coordinate integer"),startsWith(hdr[2],"%"))
   dim0<-as.integer(strsplit(hdr[3]," ")[[1]])
   v<-scan(con,integer(),quiet=TRUE)
   stopifnot(length(v)==dim0[3]*3,length(g)==dim0[1],length(b)==dim0[2])
   dim(v)<-c(3,dim0[3])
   ii<-match(v[1,],match(showG,g))
   mat<-matrix(0,length(b),length(showG),dimnames=list(NULL,showG));u<-which(!is.na(ii));mat[cbind(v[2,u],ii[u])]<-v[3,u]
   mat[,!showG%in%g]<-NA
   zz<-rowsum(v[3,],v[2,]);d<-numeric(length(b));d[as.integer(rownames(zz))]<-zz[,1]
   stopifnot(length(d)==length(b),all(d>=0),all(index%in%g))
   st<-strsplit(j,"_")[[1]]
   cbind(data.frame(sample=j,donor=st[2],region=st[3],barcode=b,library=d,features=tabulate(v[2,],length(b))),as.data.frame(mat))
 })
 kv(z,"Four_regions")
}


# ----- 10  check -----

# Public file cache, optional data extraction, and fidelity checks. No network needed for offline mode.
rawcheck<-function(){
 mode<-Sys.getenv("AD9_508_MODE","offline")
 stopifnot(mode%in%c("offline","external","download","full"))
 if(mode=="offline")return(invisible(NULL))
 dr<-Sys.getenv("AD9_508_RAW",file.path(proj,"Originals"))
 dir.create(dr,recursive=TRUE,showWarnings=FALSE)
 op<-oldto<-options(timeout=max(getOption("timeout"),10800));on.exit(options(oldto),add=TRUE);on.exit(options(op))
 mf<-rd("Downloads")
 if(mode=="external")mf<-mf[mf$included=="yes",]
 stopifnot(!anyDuplicated(mf$file),all(grepl("^[A-Za-z0-9_.-]+$",mf$file)),
    all(grepl("^https://(ftp.ncbi.nlm.nih.gov/|zenodo.org/api/records/16947475/files/|hgdownload.soe.ucsc.edu/|www.dropbox.com/s/ng036m63grykdm6/|datasets.cellxgene.cziscience.com/)",mf$url)))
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
 for(m in c("edgeR",if(mode=="full") c("Matrix","hdf5r")))if(!requireNamespace(m,quietly=TRUE))stop("Missing ",m)
 dir.create(cache,recursive=TRUE,showWarnings=FALSE)
 readCortex(dr);geoSubset(dr);invisible(gc())
 if(mode=="full"){
   message("Rebuilding Visium-SPG and GSE304497")
   speRead(file.path(dr,"vis.Rdata"));invisible(gc())
   multiBuild(file.path(dr,"GSE304497_RAW.tar"));invisible(gc())
   message("Rebuilding GSE243292 reference and transcript panels")
   readNuc(dr);invisible(gc())
   message("Rebuilding the microglia and PVM reference")
   iceBuild(file.path(dr,"ice.h5ad"));invisible(gc())
 }
 fi<-list.files(cache,pattern="[.]csv$")
 stopifnot(length(fi)==if(mode=="full")16L else 4L)
 ok<-vapply(fi,function(k){
  rf<-function(p)read.csv(file.path(p,k),check.names=FALSE,na.strings=c("","NA"))
  isTRUE(all.equal(rf(I),rf(cache),tolerance=1e-7))
 },logical(1))
 put(data.frame(file=fi,matches=ok),"Derived_check",audit)
 writeLines(capture.output(sessionInfo()),file.path(audit,"Upstream_session.txt"))
 if(!all(ok))stop("Derived data differ from archived inputs. See Derived_check.csv.")
}
rawcheck()


# ----- 11  spatial -----

# Cell2location weights are relative to the six classes available in the public object.
it<-rd("ITC_spots");fr<-rd("Four_regions")
stopifnot(nrow(it)==38115,!anyDuplicated(it$key),all(it$library==it$sum_umi),length(unique(it$sample_id))==10,
 all((it$NAbeta>1 | it$PAbeta>.108)==(it$path_Abeta=="Abeta+")),all(it$c2l_mic>=0),all(rowSums(it[c2ls])>0))
it$frac<-it$c2l_mic/rowSums(it[c2ls]);it$zone<-it$path_groups
a0<-c("KYNU","HAAO","AFMID","KMO","QPRT","NAMPT","NADSYN1","TREM2","CD163","MRC1","C1QA","CSF1R")
v0<-many(c("ITC","Multiregion"),function(s){
 x<-if(s=="ITC")it else fr
 many(a0,function(g){
   stopifnot(!anyNA(x[[g]]))
   data.frame(study=s,gene=g,n=nrow(x),nonzero_library=sum(x$library>0),positive=sum(x[[g]]>0),UMI=sum(x[[g]]),pct=100*mean(x[[g]]>0))
 })
})
pn("01_Spatial_coverage",v0)
zoneSum<-function(x){
 many(ord(x$zone),function(k){
  u<-x[x$zone==k,]
  data.frame(zone=k,spots=nrow(u),lib=sum(u$library),positive=sum(u$KYNU>0),mean_DAPI=mean(u$NDAPI),mean_Mic=mean(u$c2l_mic),mean_fraction=mean(u$frac),fraction_depth=weighted.mean(u$frac,u$library),
    as.data.frame(as.list(colSums(u[a0]))))
 })
}
byField<-function(k)many(ord(it[[k]]),function(id){
 u<-it[it[[k]]==id,]
 cbind(data.frame(subject=u$subject[1],dx=u$diagnosis[1],field=id),zoneSum(u))
})
iv<-byField("subject");ise<-byField("sample_id")
pn("02_ITC_donors",iv);pn("03_ITC_sections",ise)
contrastIt<-function(v){
 x<-v[v$dx=="AD",]
 many(c("Ab","n_Ab","both","pTau","n_both","n_pTau"),function(k){
   a<-x[x$zone==k,];b<-x[x$zone=="none",];j<-match(a$field,b$field)
   keep<-!is.na(j);a<-a[keep,];b<-b[j[keep],]
   data.frame(subject=a$subject,field=a$field,group=k,spots=a$spots,none_n=b$spots,ky=a$KYNU,ky_none=b$KYNU,
       frac=a$mean_fraction,none_frac=b$mean_fraction,delta_pp=100*(a$mean_fraction-b$mean_fraction),
       mic_diff=a$mean_Mic-b$mean_Mic,dapi_diff=a$mean_DAPI-b$mean_DAPI,delta_pp_depth=100*(a$fraction_depth-b$fraction_depth))
 })
}
idif<-contrastIt(iv);sdif<-contrastIt(ise)
pn("04_ITC_differences",idif);pn("05_ITC_section_differences",sdif)
pn("06_ITC_KYNU_locations",it[it$KYNU>0,c("subject","sample_id","diagnosis","array_row","array_col","zone","KYNU","library","NAbeta","PAbeta","c2l_mic","frac")])
pn("07_Visium_by_region",many(ord(fr$sample),function(k){
 u<-fr[fr$sample==k,]
 data.frame(sample=k,n=nrow(u),usable=sum(u$features>=10),zero=sum(u$library==0),KYNU_positive=sum(u$KYNU>0),library=sum(u$library),as.data.frame(as.list(colSums(u[a0]))))
}))
print(subset(idif,group=="Ab"))
# Descriptive stratum check for the plaque-associated contrast within the same section.
equalField<-many(ord(sdif$subject),function(d){
 z0<-sdif[sdif$subject==d,]
 many(ord(z0$group),function(k){
  a<-z0[z0$group==k,]
  data.frame(donor=d,group=k,sections=nrow(a),mean_frac=mean(a$frac),mean_none=mean(a$none_frac),delta_pp=mean(a$delta_pp),mic_diff=mean(a$mic_diff),dapi_diff=mean(a$dapi_diff))
 })
})
pn("08_ITC_equal_section",equalField)
print(subset(equalField,group=="Ab"))



# ----- 12  pvm -----

# Matched cellular origin and depth sensitivities.
my<-rd("Myeloid");ry<-rd("Rarefy")
stopifnot(identical(my[1:5],ry[1:5]),!anyDuplicated(my[c("donor","type")]))
glist<-c(nm7,"P2RY12","TMEM119","CD163","MRC1","TREM2","AIF1","C1QA")
origin<-function(b,dx="AD",metric="CPM20",nmin=20L,rare=0L){
 a<-my[my$bank==b&my$group==dx,];q<-ry[my$bank==b&my$group==dx,]
 n<-if(rare==0)a$n else q[[paste0("r",rare,"_n")]]
 t<-which(a$type=="Mic"&n>=nmin);e<-which(a$type=="PVM"&n>=nmin)
 t<-t[a$donor[t]%in%a$donor[e]];e<-e[match(a$donor[t],a$donor[e])]
 many(glist,function(g){
   y<-if(rare>0)100*q[[paste0("r",rare,"_",g)]]/n else if(metric=="detected")100*a[[paste0("det_",g)]]/n else a[[g]]/a$lib*1e6
   if(metric=="log")y<-log2(y+1)
   data.frame(bank=b,dx=dx,metric=metric,gene=g,donor=a$donor[t],nMic=n[t],nPVM=n[e],Mic=y[t],PVM=y[e],delta=y[t]-y[e])
 })
}
og<-many(c("M","R"),function(b)join(list(origin(b),origin(b,"Control"),origin(b,metric="CPM10",nmin=10),origin(b,metric="CPM50",nmin=50),
 origin(b,metric="detected"),origin(b,metric="log"),origin(b,metric="r500",rare=500),origin(b,metric="r1000",rare=1000),origin(b,metric="r2000",rare=2000))))
og$fam<-ifelse(og$gene%in%nm7,"metabolism","control")
og$key<-paste(og$bank,og$dx,og$metric,og$fam,og$gene,sep="_")
pn("09_Paired_myeloid",subset(og,metric%in%c("CPM20","r1000")))
mg<-many(split(og,og$key),function(t){
 w<-suppressWarnings(wilcox.test(t$delta,exact=FALSE,correct=TRUE))
 cbind(t[1,c("bank","dx","metric","fam","gene")],data.frame(nMic=sum(t$nMic),nPVM=sum(t$nPVM),meanMic=mean(t$Mic),meanPVM=mean(t$PVM),medMic=median(t$Mic),medPVM=median(t$PVM),
   p_signed_rank=w$p.value),simple(t$delta))
})
mg$family<-with(mg,paste(dx,metric,fam))
mg<-withinBH(mg,mg$family)
mg$q_signed_rank<-ave(mg$p_signed_rank,mg$family,FUN=function(x)p.adjust(x,method="BH"))
pn("10_Myeloid_primary",subset(mg,metric=="CPM20"&dx=="AD"))
pn("11_Myeloid_sensitivity",subset(mg,metric!="CPM20"|dx!="AD"))
print(subset(mg,gene=="KYNU",select=c(bank,dx,metric,n,meanMic,meanPVM,mean,median,plus,minus,p,q,q_signed_rank)))
# Independent class contrast and the fraction of all detected molecules assigned to a class.
nuc<-subset(rd("Nuclei_counts"),path=="A+T+")
det<-subset(rd("Nuclei_positive"),path=="A+T+")
stopifnot(identical(nuc[c("donor","type","n")],det[c("donor","type","n")]))
dist0<-many(nm7,function(g)many(types,function(k){
 a<-nuc$type==k
 data.frame(gene=g,type=k,nuclei=sum(nuc$n[a]),counts=sum(nuc[[g]][a]),detected=sum(det[[g]][a]),pct_nuclei=100*sum(det[[g]][a])/sum(nuc$n[a]),pct_counts=100*sum(nuc[[g]][a])/sum(nuc[[g]]),mean_CPM=mean(1e6*nuc[[g]][a]/nuc$lib[a]))
}))
pn("12_Molecule_attribution",dist0)
cls<-bh(many(nm7,function(g){
 d<-data.frame(donor=nuc$donor,zone=nuc$type,value=lg(nuc[[g]]*1e6/(nuc$lib*nuc$tmm)))
 w<-Fsmall(d[nuc$n>=20,],"value",types[1:6])
 cbind(data.frame(gene=g),paired(w[,1]-rowMeans(w[,-1])))
}))
pn("13_Microglia_vs_other",cls)
# Context only. Diagnostic group differences are between individuals, without adjustment.
mx<-many(c("M","R"),function(b)many(nm7,function(g){
 t<-subset(og,bank==b&metric=="CPM20"&gene==g)
 z<-t.test(t$delta[t$dx=="AD"],t$delta[t$dx=="Control"])
 data.frame(bank=b,gene=g,nAD=sum(t$dx=="AD"),nCtrl=sum(t$dx=="Control"),AD_minus_ctrl=diff(rev(z$estimate)),lo=z$conf.int[1],hi=z$conf.int[2],p=z$p.value)
}))
pn("14_Diagnosis_comparison",bh(mx))



# ----- 13  mix -----

# Cross-platform composition sensitivity. Fit normalized non-negative RNA weights.
lc<-rd("LCM_counts");x<-rd("LCM_extra_raw");x<-x[match(lc$sample,x$sample),]
rf<-rd("Reference_profiles");mm<-rd("Reference_markers")
stopifnot(identical(lc$sample,x$sample),all(lc[targets]==x[targets]),!any(mm$gene%in%exclude))
hi<-subset(rd("Geo_markers"),dx=="AD")
geoQC<-bh(many(names(hi)[-c(1:3)],function(g){
 m<-Fsmall(hi,g);cbind(data.frame(gene=g),paired(m[,"P"]-m[,"A"]))
}))
pn("15_Hippocampal_marker_audit",geoQC)
controls<-c("P2RY12","TMEM119","CD163","MRC1","TREM2","MSR1")
stopifnot(all(controls%in%names(x)))
# Exact least-squares for seven or fewer columns via coordinate descent, KKT checked.
nnfit<-function(M,Y){
  h<-crossprod(M);b<-crossprod(M,Y);p<-nrow(b)
  w<-matrix(0,p,ncol(b))
  for(i in 1:2000){
   old<-w
   for(k in seq_len(p))w[k,]<-pmax(0,w[k,]+(b[k,]-h[k,,drop=FALSE]%*%w)/h[k,k])
   if(max(abs(old-w))<1e-11)break
  }
  grad<-h%*%w-b;stopifnot(max(abs(grad[w>1e-8]))<1e-6,all(grad> -1e-6),all(colSums(w)>0))
  w<-t(w);colnames(w)<-colnames(M)
  w/rowSums(w)
}
getRef<-function(omit="none",how="main"){
 r<-rf[rf$donor!=omit,]
 k<-mm[mm$omit==omit,];if(how=="top20")k<-k[k$rank<=20,]
 if(how=="second")k<-k[k$rank>20,]
 if(how=="GeoTrim")k<-k[!(k$gene%in%geoQC$gene[abs(geoQC$mean)>.25]),]
 tc<-if(how=="noEnd")types[-7]else types
 k<-k[k$type%in%tc,]
 refs<-t(mavg(rate(r[c(k$gene,nm7)],r$lib),r$type))[ ,tc,drop=FALSE]
 m<-refs[k$gene,,drop=FALSE]
 d<-apply(m,1,max)*sqrt(as.numeric(table(k$type)[k$type]))
 if(how=="unweighted")d<-rep(max(m),nrow(m))
 list(g=k$gene,source=k$type,scale=d,M=m/d,profiles=refs[nm7,,drop=FALSE])
}
applyMix<-function(r,y,den,how="main"){
 q<-t(rate(y[r$g],den))/r$scale
 if(how!="median")return(nnfit(r$M,q))
 w<-sapply(colnames(r$M),function(k){i<-r$source==k;apply(q[i,,drop=FALSE]/r$M[i,k],2,median)})
 w/rowSums(w)
}
# Hold out an entire donor, reselect the reference features and recover the donor's observed pooled RNA contributions.
cv<-many(ord(rf$donor),function(d){
 r<-getRef(d);a<-rf[rf$donor==d,];m<-colSums(a[r$g])
 w<-applyMix(r,as.data.frame(as.list(m),check.names=FALSE),sum(a$lib))
 data.frame(donor=d,type=types,observed=a$lib[match(types,a$type)]/sum(a$lib),estimated=as.numeric(w))
})
pn("16_Heldout_reference",cv)
pn("17_Reference_error",many(types,function(k){
 a<-cv[cv$type==k,];data.frame(type=k,n=nrow(a),mae_pp=100*mean(abs(a$observed-a$estimated)),bias_pp=100*mean(a$estimated-a$observed),rho=cor(a$observed,a$estimated,method="spearman"))
}))
r0<-getRef();w0<-applyMix(r0,x,lc$depth)
pn("18_RNA_weights",cbind(lc[c("donor","zone","sample","depth","tmm")],w0))
# W is a relative transcript contribution, not number of individual microglia.
siteid<-paste(lc$donor,lc$zone);don<-paste0("AD",1:10)
jj<-function(k)match(paste(don,k),siteid)
ii<-jj("P");jj0<-jj("A");stopifnot(!anyNA(ii),!anyNA(jj0))
wt<-bh(many(types,function(g)cbind(data.frame(type=g,near=mean(w0[ii,g])*100,far=mean(w0[jj0,g])*100),paired((w0[ii,g]-w0[jj0,g])*100))))
pn("19_RNA_contrasts",wt)
# Calibrate to each donor's observed distant expression in CPM. Only reference composition changes.
# Predicted near = distant rate times ratio of sums of the fixed class profiles.
# Counterfactual and observed changes use the same scale, including offset for the main model.
fitPart<-function(how="main",o="none",zone="P"){
 r<-getRef(o,how);w<-applyMix(r,x,lc$depth,how);mu<-r$profiles
 if(how=="micOnly")mu[,colnames(mu)!="Mic"]<-0
 if(how=="medProfile"){
   for(k in types)mu[,k]<-apply(rate(rf[rf$type==k,nm7],rf$lib[rf$type==k]),2,median)
 }
 y<-w%*%t(mu)
 i<-jj(zone);b<-jj0
 many(nm7,function(g){
   z<-lc[[g]]*1e6/lc$depth
   if(how!="noTMM" && how!="raw")z<-z/lc$tmm
   if(how=="raw"&&any(z[c(i,b)]<=0))return(NULL)
   logf<-function(x)if(how=="raw")log2(x)else if(how=="offset1")log2(x+1)else lg(x)
   pred<-z[b]*y[i,g]/y[b,g];a<-logf(z[i])-logf(z[b]);c0<-logf(pred)-logf(z[b])
   df1<-data.frame(model=how,omitted=o,zone=zone,gene=g,donor=don,far=z[b],near=z[i],predicted=pred,observed=a,composition=c0,residual=a-c0,weight_A=w[b,"Mic"],weight_P=w[i,"Mic"]);df1[is.finite(df1$residual),]
 })
}
mod<-c("main","top20","second","unweighted","median","noEnd","GeoTrim","medProfile","micOnly","offset1","noTMM","raw")
part<-join(list(many(mod,fitPart),many(c("PP","NFT"),function(j)fitPart(zone=j)),
 many(ord(rf$donor),function(j)fitPart(o=j))))
stopifnot(!anyNA(part),max(abs(part$observed-part$composition-part$residual))<1e-8)
pd<-subset(part,model=="main"&omitted=="none")
pn("20_Mixture_by_donor",pd)
sumPart<-function(x)many(split(x,with(x,paste(model,omitted,zone,gene))),function(a){
 cbind(a[1,c("model","omitted","zone","gene")],data.frame(observed=mean(a$observed),composition=mean(a$composition)),paired(a$residual))
})
mf<-sumPart(part)
base<-subset(mf,model=="main"&omitted=="none")
base<-withinBH(base,base$zone)
pn("21_Mixture_residuals",base)
pn("22_Weight_sensitivity",subset(mf,zone=="P"&omitted=="none"))
pn("23_Omit_reference_donor",subset(mf,omitted!="none"))
print(wt[,c("type","far","near","mean","p","q")]);print(subset(mf,zone=="P"&gene=="KYNU"&omitted=="none",select=c(model,observed,composition,mean,p)))
# Relative to distinct microglial, pan-myeloid and perivascular markers. Reference shifts are themselves biological readouts.
mark8<-list(Homeo=pan$Homeo,Myeloid=pan$Myeloid,MicPair=c("P2RY12","TMEM119"),PVMPair=c("CD163","MRC1"),PVM1="CD163",PVM2="MRC1")
adj<-many(names(mark8),function(nm){
 ge<-mark8[[nm]];d<-lg(rate(x[ge],lc$depth*lc$tmm))
 delta<-rowMeans(d[ii,,drop=FALSE]-d[jj0,,drop=FALSE])
 many(c(nm7,"TREM2","MSR1"),function(g){
   t<-lg(x[[g]]*1e6/(lc$depth*lc$tmm));dd<-t[ii]-t[jj0]
   cbind(data.frame(ref=nm,gene=g,raw=mean(dd),shift=mean(delta)),paired(dd-delta))
 })
})
pn("24_Marker_references",withinBH(adj,adj$ref))
markers8<-bh(many(unique(c(unlist(mark8),"TREM2","MSR1")),function(g){
 t<-lg(x[[g]]*1e6/(lc$depth*lc$tmm))
 cbind(data.frame(gene=g,nz_near=sum(x[[g]][ii]>0),nz_far=sum(x[[g]][jj0]>0)),paired(t[ii]-t[jj0]))
}))
pn("25_Marker_change",markers8)
# Multi-gene branch scores, and the influence of dropping KYNU.
branch8<-many(c("Kyn","Kyn_no_KYNU","NAMPT_minus_Kyn"),function(k){
 t<-pd[pd$zone=="P",];gg<-if(k=="Kyn_no_KYNU")setdiff(pan$Kyn,"KYNU")else pan$Kyn
 r<-mavg(as.matrix(t[t$gene%in%gg,c("observed","composition","residual")]),t$donor[t$gene%in%gg])
 if(k=="NAMPT_minus_Kyn"){
  j<-match(rownames(r),t$donor[t$gene=="NAMPT"])
  r<-as.matrix(t[t$gene=="NAMPT",colnames(r)])[j,]-r
 }
 many(colnames(r),function(v)cbind(data.frame(score=k,component=v),paired(r[,v])))
})
pn("26_Branch_scores",withinBH(branch8,branch8$component))
# Worst-case null in which the entire KYNU signal scales with one lineage, compared on raw CPM.
g<-lc$KYNU/lc$depth;f1<-g[ii]/g[jj0];f2<-ifelse(w0[jj0,"Mic"]>0,w0[ii,"Mic"]/w0[jj0,"Mic"],NA_real_)
pn("27_Required_Mic_change",data.frame(donor=don,KYNU_ratio=f1,Mic_ratio=f2,Mic_A=w0[jj0,"Mic"],Mic_P=w0[ii,"Mic"],required_P=ifelse(is.na(f2),NA,w0[jj0,"Mic"]*f1),ratio_of_ratios=f1/f2))



# ----- 14  sea -----

# SEA-AD. Use existing project measurements from the immune subclass with mapped MG states.
s<-rd("S_libraries");ph<-rd("SEA_path");sf<-subset(rd("S_factors"),scope=="SEA"&min_n==20)
se<-s[match(sf$id,s$id),];se$tmm<-sf$tmm
addr<-function(x)paste(x$donor,x$region,x$assay)
regkey<-function(x)paste(x$donor,x$region)
stopifnot(!anyDuplicated(ph[c("donor","region")]),!anyDuplicated(se[c("donor","region","assay","state")]))
for(k in c("MG0","MG2")){
 a<-s[s$state==k,];v<-a$n[match(addr(se),addr(a))];v[is.na(v)]<-0
 all0<-s[s$state=="All",]
 se[[k]]<-v/all0$n[match(addr(se),addr(all0))]
}
k<-match(regkey(se),regkey(ph))
se$AB<-log2(1+ph$A6E10[k]);se$tauA<-log2(1+ph$AT8[k]);se$cell<-paste(se$region,se$assay)
se$depth<-log2(se$lib/se$n);se$yield<-log2(se$n);se$ADNC<-ph$ADNC[k]
stopifnot(all(se$n>=20),all(se$MG0+se$MG2<1.0000001))
for(g in index)se[[g]]<-lg(se[[paste0("umi_",g)]]/(se$lib*se$tmm)*1e6)
pn("28_Regional_input",se)
seaModel<-function(d,kind="mix",min_n=20,high=FALSE,drop_region="",whichG=index){
 d<-d[d$n>=min_n&!is.na(d$AB)&!is.na(d$tauA)&d$region!=drop_region,]
 if(high)d<-d[d$ADNC%in%c("Intermediate","High"),]
 # Exclude single-region donors and design cells with fewer than 3 donors.
 repeat{
  nn<-nrow(d);d<-d[ave(d$n,d$cell,FUN=length)>=3,]
  d<-d[ave(as.numeric(factor(d$region)),d$donor,FUN=function(x)rep(length(unique(x)),length(x)))>=2,]
  if(nrow(d)==nn)break
 }
 stopifnot(nrow(d)>10)
 # Inverse assay multiplicity. Give each region the same total weight within donor.
 wt<-1/ave(d$n,regkey(d),FUN=length)
 X0<-model.matrix(~factor(donor)+factor(cell)+depth+yield,d)
 if(kind!="noTau")X0<-cbind(X0,tau=d$tauA)
 if(kind%in%c("mix","noTau","raw","det"))X0<-cbind(X0,MG0=d$MG0,MG2=d$MG2)
 X<-cbind(X0,AB=d$AB)
 Q<-qr(X*sqrt(wt));stopifnot(Q$rank==ncol(X))
 # Frisch-Waugh-Lovell coefficient with CR1 variance and donor t reference.
 xr<-qr.resid(qr(X0*sqrt(wt)),d$AB*sqrt(wt));ss<-sum(xr^2)
 nd<-length(unique(d$donor));n<-nrow(d);df<-n-ncol(X)
 many(whichG,function(g){
  y<-if(kind=="raw")lg(d[[paste0("umi_",g)]]/d$lib*1e6)else if(kind=="det")100*d[[paste0("pos_",g)]]/d$n else d[[g]]
  b<-sum(xr*y*sqrt(wt))/ss
  res<-qr.resid(Q,y*sqrt(wt))
  sc<-rowsum(xr*res,d$donor)
  se0<-sqrt(sum(sc^2)*nd/(nd-1)*(n-1)/df)/ss
  h<-qt(.975,nd-1)*se0
  data.frame(state=unique(d$state),model=kind,min_n=min_n,high=high,omit=drop_region,gene=g,
    donors=nd,regions=length(unique(d$region)),records=n,pairs=length(unique(regkey(d))),beta=b,se=se0,lo=b-h,hi=b+h,p=2*pt(-abs(b/se0),nd-1))
 })
}
u<-subset(se,state=="All");df0<-bh(seaModel(u))
pn("29_AB_region_adjusted",df0)
sfm<-join(list(seaModel(u,"base"),seaModel(u,"noTau"),seaModel(u,"mix",50),seaModel(u,"mix",20,TRUE),seaModel(u,"raw"),seaModel(u,"det")))
pn("30_AB_sensitivity",withinBH(sfm,with(sfm,paste(model,min_n,high))))
st0<-bh(many(c("MG0","MG2"),function(v)seaModel(se[se$state==v,],"state")))
pn("31_AB_within_state",st0)
pn("32_Omit_region",many(ord(u$region[!is.na(u$AB)]),function(v)seaModel(u,drop_region=v,whichG="KYNU")))
print(subset(rbind(df0,st0),gene=="KYNU"))
print(subset(sfm,gene=="KYNU"))



# ----- 15  rob8 -----

# Two-source resampling. Hold marker lists fixed, resample the eight reference donors as complete panels
# then resample ten LCM donors as intact within-donor series. No pseudo-replicated spots.
jointboot<-function(B=2000L){
 set.seed(50816L)
 refs<-ord(rf$donor);keys<-c(r0$g,nm7)
 banks<-lapply(refs,function(k){
  a<-rf[rf$donor==k,];t(rate(a[keys],a$lib)[match(types,a$type),])
 })
 cpm<-t(rate(x[r0$g],lc$depth))
 d0<-rate(lc[nm7],lc$depth*lc$tmm)
 d0a<-d0[jj0,];observed<-lg(d0[ii,])-lg(d0a)
 e<-new.env(parent=emptyenv())
 bj<-matrix(NA_real_,B,length(nm7)*2+1)
 coeff<-sqrt(40)
 for(b in seq_len(B)){
   r<-Reduce("+",banks[sample.int(8,8,TRUE)])/8
   m<-r[r0$g,,drop=FALSE];colnames(m)<-types
   sc<-do.call(pmax,as.data.frame(m))*coeff
   w<-nnfit(m/sc,cpm/sc)
   y<-w%*%t(r[nm7,,drop=FALSE])
   z<-lg(d0a*y[ii,]/y[jj0,])-lg(d0a)
   ix<-sample.int(10,10,TRUE)
   bj[b,]<-c(colMeans(z[ix,]),colMeans((observed-z)[ix,]),100*mean((w[ii,1]-w[jj0,1])[ix]))
 }
 colnames(bj)<-c(paste0("composition_",nm7),paste0("residual_",nm7),"mic_pp")
 bj
}
bj<-jointboot()
stopifnot(all(is.finite(bj)))
pn("33_Joint_bootstrap",as.data.frame(bj))
pn("34_Resampling_intervals",many(colnames(bj),function(k){
 a<-bj[,k];data.frame(term=k,B=nrow(bj),q025=quantile(a,.025),median=median(a),q975=quantile(a,.975))
}))
# PVM scenario, relative RNA under two limiting assumptions. The fractions are not fitted values.
pvmScenario<-many(c("M","R"),function(b){
 a<-subset(mg,bank==b&gene=="KYNU"&metric=="CPM20"&dx=="AD")
 ratio<-a$meanPVM/a$meanMic
 many(c(0,.25,.5,.75,1),function(f0)many(c(0,.25,.5,.75,1),function(f1){
    rate0<-function(f){
     v<-r0$profiles["KYNU",];v["Mic"]<-v["Mic"]*(1+(ratio-1)*f)
     as.vector(w0%*%v)
    }
    y<-lc$KYNU*1e6/(lc$depth*lc$tmm)
    pr<-lg(y[jj0]*rate0(f1)[ii]/rate0(f0)[jj0])-lg(y[jj0])
    d<-lg(y[ii])-lg(y[jj0])
    data.frame(bank=b,PVM_A=f0,PVM_P=f1,reference_ratio=ratio,observed=mean(d),composition=mean(pr),residual=mean(d-pr))
 }))
})
pn("35_PVM_scenarios",pvmScenario)
# Check impact of systematic expression changes in the marker panel. This is a hypothetical sensitivity range.
penalty<-many(c(.5,.75,1,1.25,1.5,2,2.5,3),function(mult){
 a<-x;sel<-r0$g[r0$source=="Mic"]
 a[ii,sel]<-a[ii,sel]/mult
 ww<-applyMix(r0,a,lc$depth)
 pred<-ww%*%r0$profiles["KYNU",]
 y<-lc$KYNU*1e6/(lc$depth*lc$tmm)
 pr<-lg(y[jj0]*pred[ii]/pred[jj0])-lg(y[jj0]);d<-lg(y[ii])-lg(y[jj0])
 cbind(data.frame(multiplier=mult,near=mean(ww[ii,1]),far=mean(ww[jj0,1]),composition=mean(pr)),paired(d-pr))
})
pn("36_Marker_induction_scenarios",penalty)
# Descriptive checks to avoid pseudo-replication at low coverage.
pn("37_Spatial_totals",many(ord(it$diagnosis),function(k)zoneSum(it[it$diagnosis==k,])|>transform(dx=k)))
pn("38_Myeloid_flow",many(c("M","R"),function(b)many(c("AD","Control"),function(k){
 a<-my[my$bank==b&my$group==k,];d<-ord(a$donor)
 v<-function(key){j<-a[a$type==key,];z<-j$n[match(d,j$donor)];z[is.na(z)]<-0;z}
 data.frame(bank=b,group=k,donor=d,Mic=v("Mic"),PVM=v("PVM"),paired=v("Mic")>=20&v("PVM")>=20)
})))
# Marker panel drift at the hippocampal plaque interface.
sc<-rowMeans(hi[-(1:3)])
a<-Fsmall(data.frame(donor=hi$donor,zone=hi$zone,v=sc),"v")
pn("39_Reference_shift",cbind(data.frame(k=ncol(hi)-3),paired(a[,"P"]-a[,"A"])))
print(outRead(34)[c(1,8,15),]);print(penalty[,c("multiplier","composition","mean","p")])



# ----- 16  raw8 -----

# Use the same distant calibration for the core and periplaque predictions.
# Confirm endpoint changes in the 7-gene family, with secondary zones kept distinct.
raw8<-many(c("P_A","PP_A","P_PP"),function(key){
  z<-strsplit(key,"_",fixed=TRUE)[[1]]
  many(nm7,function(g){
    get8<-function(zone){
       r<-pd[pd$gene==g&pd$zone==zone,]
       stopifnot(identical(r$donor,don))
       r[c("observed","composition","residual")]
    }
    u<-get8(z[1]);if(z[2]!="A") u<-u-get8(z[2])
    many(names(u),function(k)cbind(data.frame(contrast=key,gene=g,component=k),paired(u[[k]])))
  })
})
raw8<-withinBH(raw8,paste(raw8$contrast,raw8$component))
raw8$q_three_contrasts<-ave(raw8$p,raw8$component,FUN=function(p)p.adjust(p,method="BH"))
pn("40_Zone_comparisons",raw8)


# ----- 17  plots -----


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


# ----- 18  f1 -----

# Quantitative plots follow the same dimensions as the previous AD9 panels.
nt<-function(x,y,s)tx(x,y,s,10.3,muted,0)
ky<-function(x,y,s,c){dot(x,y,c,1.05);tx(x+1.35,y,s,10.4,c,0,2)}
figA<-function(){
 mark(1,97.7,"a","Aβ and KYNU in human inferior temporal cortex")
 tx(99,97.7,"3 AD donors   ·   7 sections",11.6,muted,1,2)
 ky(2,94.1,"Aβ only",rust);ky(15,94.1,"Aβ + pTau",purple);ky(30.6,94.1,"pTau only","#88A7BF");ky(47,94.1,"Other spots","#8498A1")
 dot(65.3,94.1,ink,1.42,"white");dot(65.3,94.1,ink,.52);tx(67.0,94.1,"KYNU detected",10.6,ink,0,2)
 tx(99,94.1,"Visium-SPG",10.8,muted,1)
 a<-subset(it,diagnosis=="AD");kk<-unique(a[c("subject","sample_id")]);kk<-kk[order(kk$subject,kk$sample_id,method="radix"),]
 for(j in 1:7){
  x<-1.15+(j-1)*14.04
  r<-a[a$sample_id==kk$sample_id[j],]
  cl<-c(none="#DFE7EA",n_pTau="#DFE7EA",n_both="#DFE7EA",n_Ab="#DFE7EA",pTau="#87A9C2",Ab=rust,both=purple)[r$zone]
  x0<-x+6.65+(r$array_col-63)*.099;y0<-83.1-(r$array_row-38)*sqrt(3)*.099*1.059
  grid::grid.points(x0/100,y0/100,default.units="npc",pch=16,size=grid::unit(.54,"mm"),gp=grid::gpar(col=cl))
  for(h in which(r$KYNU>0)){dot(x0[h],y0[h],ink,1.03,"white");dot(x0[h],y0[h],ink,.42)}
  tx(x+6.7,91.55,paste0(r$subject[1]," · ",sum(kk$subject[1:j]==r$subject[1])),10.1,ink,.5,2)
  tx(x+6.7,74.7,sprintf("%d / %s",sum(r$KYNU>0),format(nrow(r),big.mark=",")),10.4,muted)
 }
 nt(1.3,71.7,"Counts below each section show KYNU-positive spots / all spots. Aβ-only spots had no KYNU counts across the three donors.")
 lineH(69.5);ln(47.8,38.1,47.8,68.7)
 mark(1,67,"b","Inferred microglial fraction")
 nt(1.2,63.4,"Inferior temporal cortex   ·   mean across spots")
 ky(2,60.1,"No lesion or adjacency",blue);ky(31.1,60.1,"Aβ only",rust)
 r<-subset(outRead(4),group=="Ab");f<-xx(10,39,14,21)
 for(i in 14:21){ln(f(i),43.8,f(i),57.6);tx(f(i),42.45,i,10,muted)}
 for(i in 1:3){
   y<-55.4-(i-1)*4.6;tx(1.2,y,r$subject[i],10.7,ink,0)
   xa<-f(100*r$none_frac[i]);xb<-f(100*r$frac[i])
   ln(xa,y,xb,y,faint2,3.6);dot(xa,y,blue,1.29);dot(xb,y,rust,1.13)
   tx(46.6,y,fmt(r$delta_pp[i],2),10.8,ink,1,2)
 }
 tx(24,39.85,"Cell2location fraction (%)",10.3,ink,.5,2);tx(46.6,57.7,"Δ pp",9.3,muted,1)
 mark(49.2,67,"c","Myeloid RNA weight by plaque zone")
 nt(49.5,63.4,"Superior temporal gyrus   ·   10 paired AD donors")
 a<-outRead(18);dd<-paste0("AD",1:10)
 m<-sapply(c("A","PP","P"),function(k)100*a$Mic[match(paste(dd,k),paste(a$donor,a$zone))])
 f<-xx(43.5,59.9,0,max(20,max(m)));xp<-c(58,75,92)
 for(i in seq(0,20,5)){ln(54.6,f(i),98.5,f(i));tx(53.7,f(i),paste0(i,"%"),9.6,muted,1)}
 for(i in 1:10){curve1(xp,f(m[i,]),"#B2C5CD",1.2);for(j in 1:3)dot(xp[j],f(m[i,j]),"white",.8,"#92ADBB")}
 curve1(xp,f(colMeans(m)),teal,3)
 for(i in 1:3){dot(xp[i],f(mean(m[,i])),"white",1.6,teal);tx(xp[i]+1.1,f(mean(m[,i]))+c(2.2,2.6,1.12)[i],sprintf("%.2f%%",mean(m[,i])),10.4,teal,0,2)
 tx(xp[i],40.7,c("Distant","Periplaque","Core")[i],10.6,ink,.5,2)}
 lineH(37.8);ln(55,1.5,55,37)
 mark(1,35.25,"d","KYNU in plaque cores versus distant tissue")
 ky(2,31.85,"Observed",rust);ky(15.3,31.85,"Predicted from composition",teal);tx(53.3,31.85,"Δ log₂",10.4,muted,1)
 r<-subset(outRead(20),zone=="P"&gene=="KYNU")
 f<-xx(8.3,52.9,-.5,2.75);axis1(f,29.3,4.1,seq(-.5,2.5,.5))
 for(i in 1:10){
   y<-28.1-(i-1)*2.54
   tx(1.2,y,r$donor[i],10.4,ink,0)
   xa<-f(r$observed[i]);xb<-f(r$composition[i])
   ln(xa,y,xb,y,faint2,2.7);dot(xa,y,rust,1.1);dot(xb,y,teal,.99)
 }
 mark(56.5,35.25,"e","Residual across reference choices")
 nt(56.7,31.85,"KYNU   ·   observed minus predicted Δ log₂")
 r<-subset(outRead(22),gene=="KYNU")
 m<-c("main","top20","second","unweighted","GeoTrim","median","noEnd","medProfile")
 labs<-c("Primary","Top 20","Ranks 21–40","Equal scale","GeoMx trim","Marker median","No endothelium","Profile median")
 f<-xx(75,92.3,-.25,.45)
 axis1(f,29.3,4.1,c(-.2,0,.2,.4))
 for(i in 1:8){
  y<-27.7-(i-1)*3.10;t<-r$mean[r$model==m[i]];co<-if(i==1)rust else if(t>0)teal else blue
  tx(56.65,y,labs[i],10.3,if(i==1)rust else ink,0,if(i==1)2 else 1)
  ln(f(0),y,f(t),y,co,2.7);dot(f(t),y,co,1.05);tx(99,y,fmt(t),10.2,co,1,2)
 }
}
figOut(Figs,"Figure_1_Spatial",figA)


# ----- 19  f2 -----

figB<-function(){
 a<-subset(outRead(9),dx=="AD"&metric=="CPM20"&gene=="KYNU")
 stopifnot(all(c(a$Mic,a$PVM)>=50),all(c(a$Mic,a$PVM)<=1100))
 for(j in 1:2){
  b<-c("M","R")[j];k<-(j-1)*50;r<-a[a$bank==b,]
  mark(k+1,97.7,letters[j],paste0("KYNU in ",c("MSSM","RADC")[j],"   ·   ",nrow(r)," AD donors"))
  ky(k+2.0,94.0,sprintf("PVM higher    %d",sum(r$PVM>r$Mic)),rust)
  ky(k+25.0,94.0,sprintf("Microglia higher    %d",sum(r$PVM<r$Mic)),teal)
  f<-xx(k+9.0,k+47.6,log2(50),log2(1100));g<-xx(65.4,91.3,log2(50),log2(1100))
  for(t in c(60,120,240,480,960)){
   x<-f(log2(t));y<-g(log2(t))
   ln(x,65.4,x,91.3);ln(k+9,y,k+47.6,y)
   tx(x,63.6,t,10.3,muted);tx(k+7.7,y,t,10.3,muted,1)
  }
  grid::grid.text("PVM  (CPM)",(k+2.1)/100,.7835,rot=90,gp=grid::gpar(col=ink,fontsize=11,fontface=2))
  ln(k+9,65.4,k+47.6,91.3,muted,1.2,2)
  for(i in order(r$Mic)){
    col<-if(r$PVM[i]>r$Mic[i])rust else teal
    dot(f(log2(r$Mic[i])),g(log2(r$PVM[i])),alpha1("white",.88),if(j==1)1.05 else 1.24,alpha1(col,.79))
  }
  tx(k+28.3,61.0,"Microglia  (CPM)",11,ink,.5,2)
 }
 ln(50,59.5,50,98.5);lineH(58.6);ln(49.4,1.2,49.4,57.8)
 mark(1,56.0,"c","Cell-type contrasts by gene")
 nt(1.2,52.6,"log₂ (mean microglial CPM / mean PVM CPM)")
 a<-subset(outRead(10),dx=="AD")
 genes2<-c(nm7,"P2RY12","TMEM119","CD163","MRC1")
 for(j in 1:2){
  x<-17.1+18.2*(j-1);b<-c("M","R")[j]
  tx(x,49.0,c("MSSM","RADC")[j],10.7,ink,.5,2);tx(x+8.8,49.0,"BH q",10.2,muted,.5,2)
  for(i in seq_along(genes2)){
   y<-45.8-(i-1)*3.74-ifelse(i>7,1.1,0)
   if(j==1)tx(1.3,y,genes2[i],10.4,if(i==1)rust else ink,0,if(i==1)4 else 3)
   l<-a[a$bank==b&a$gene==genes2[i],]
   tile(x,y,8.65,3.43,log2(l$meanMic/l$meanPVM),1.25)
   tx(x+8.8,y,pp(l$q),9.8,if(l$q<.05)ink else muted,.5,if(l$q<.05)2 else 1)
  }
 }
 ln(1.2,21,48,21,faint2)
 tx(1.2,2.8,"PVM higher",10.4,rust,0,2);tx(47.8,2.8,"Microglia higher",10.4,teal,1,2)
 for(i in 0:100)boxg(13.7+i*.17,2.8,.19,1.4,dive(i-50,50))
 mark(50.9,56,"d","KYNU detection at equal depth")
 nt(51.1,52.6,"Expected positive nuclei (%)   ·   donor means")
 ky(52,49.1,"Microglia",teal);ky(65.6,49.1,"PVM",rust)
 tx(98.7,49.1,"UMIs / nucleus",10.3,muted,1)
 a<-subset(outRead(11),dx=="AD"&gene=="KYNU")
 f<-xx(61.1,90,4,38)
 for(i in seq(5,35,10)){ln(f(i),32.2,f(i),46.9);tx(f(i),30.8,i,10,muted)}
 for(j in 1:2){
  boxg(55,43.1-7.5*(j-1),8.2,6.7,paper)
  tx(55,43.1-7.5*(j-1),c("MSSM","RADC")[j],10.3,ink,.5,2)
  for(i in 1:3){
    y<-45.4-(i-1)*2.29-7.5*(j-1);l<-c(500,1000,2000)[i]
    r<-a[a$bank==c("M","R")[j]&a$metric==paste0("r",l),]
    x<-f(r$meanMic);z<-f(r$meanPVM)
    ln(x,y,z,y,muted,2);dot(x,y,teal,1.09);dot(z,y,rust,1.09)
    tx(98.5,y,format(l,big.mark=","),10.2,ink,1,if(i==2)2 else 1)
  }
 }
 ln(50.8,28.8,99,28.8,faint2)
 mark(50.9,26.2,"e","Regional Aβ burden and KYNU")
 nt(51.1,22.9,"SEA-AD   ·   within-donor slope and 95% CI")
 a<-rbind(subset(outRead(30),model=="base"&gene=="KYNU"),subset(outRead(29),gene=="KYNU"),subset(outRead(31),gene=="KYNU"))
 stopifnot(nrow(a)==4)
 f<-xx(68.5,91,-.2,.2);axis1(f,18.4,6.4,seq(-.2,.2,.1))
 tx(96.4,19.9,"BH q",10,muted,.5,2);tx(51.1,19.9,"Model",10,muted,0,2)
 for(i in 1:4){
  y<-17.1-(i-1)*3.07;co<-c(muted,teal,blue,purple)[i]
  tx(51.1,y,c("Base","State-adjusted","MG0","MG2")[i],10.4,co,0,2)
  ln(f(a$lo[i]),y,f(a$hi[i]),y,co,2.2);dot(f(a$beta[i]),y,co,1.11)
  tx(96.4,y,pp(a$q[i]),10.2,ink)
 }
 tx(79.8,2.35,"β per unit of log₂ (1 + 6E10 area %)",10.7,ink,.5,2)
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
 stopifnot(length(ids)==40,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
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
 zip_files(file.path(out,"Report","AD9_Stage5_0_8_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_8_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_8_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 40 tables. Results written to ",out)
 invisible(out)
}
  main()
})
