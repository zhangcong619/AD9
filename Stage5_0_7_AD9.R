# AD9  |  R source only  |  A07
# Local input directory: AD9_Stage5_0_7/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_7.zip
# Archive SHA-256: 7d86844bd4aed1c663c161e6b82ad4d259e0ba052e2bb95e98286fd68a731112
# Original R SHA-256: 1d536fd8dcb9a1453acfdba4c2f988530d5217af13ef6fb45fab78d267a4d07e
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9  | Stage 5.0.7  |  Human AD plaque zones, HAAO and kynurenine-NAD transcripts
# source("E:/AD9/Stage5_0_7_AD9.R", encoding="UTF-8")
# Standard R >= 4.3, with Cairo. Requires no network or R packages by default.
# Optional: set AD9_507_MODE=full for original GEO reconstruction, including the single-nucleus matrix and the panel coverage archive.
# This mode needs readxl, edgeR, jsonlite and hdf5r. AD9_507_RAW sets the download cache.
# AD9_507_MODE=external rebuilds the two spatial studies from all 14 bundled files.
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
 proj<-file.path(root,"AD9_Stage5_0_7")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="61f91b3121d8f43fbcbfa7310b225283")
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



# ----- 02  geo -----

readGeo<-function(dr){
 file<-function(q)file.path(dr,q)
 # Use the post-QC AOI sample IDs and the independent GEO disease and treatment labels.
 a<-read.csv(file("Processed_count_metadata_matrix.csv"),check.names=FALSE,stringsAsFactors=FALSE)
 sx<-soft(dr,306381);s<-fld(sx,"characteristics_ch1")
 mm<-data.frame(sample=gsub("[.]","-",sub("[.]dcc$","",fld(sx,"title"))),gsm=fld(sx,"geo_accession"),
    dx=pick(s,"group"),zone=pick(s,"treatment"),age=pick(s,"age"),braak=pick(s,"braak"),sex=pick(s,"Sex"),area=as.numeric(pick(s,"area")),apoe=pick(s,"apoe"))
 j<-match(a$sampleID,mm$sample)
 stopifnot(nrow(a)==215,nrow(mm)==270,!anyNA(j),!anyDuplicated(a$sampleID),!anyDuplicated(mm$sample))
 mm$in_final<-mm$sample%in%a$sampleID
 mm$donor<-a$subjectID[match(mm$sample,a$sampleID)]
 mm$author_dx<-a$Diagnosis[match(mm$sample,a$sampleID)]
 mm$author_zone<-a$ROI_type[match(mm$sample,a$sampleID)]
 kv(mm,"Geo_sample_flow")
 stopifnot(all(mm$zone[j]==a$ROI_type),all(mm$dx[j]==ifelse(a$Diagnosis=="AD","AD","CU-AP")),all(mm$area[j]==a$area))
 d<-mm[j,];d$slide<-a$Slide;d$batch<-a$Batch;d$roi<-a$roi
 d$area_a<-a$area;d$seg<-a$segment
 d$zone<-a$ROI_type;d$dx<-ifelse(a$Diagnosis=="AD","AD","CU-AP")
 gs<-names(a)[20:ncol(a)]
 kv(cbind(d,sel(t(as.matrix(a[gs])))),"Geo_processed")
 d2<-many(c("P_vs_A","P_vs_PP","PP_vs_A"),function(contrast){
  u<-read.csv(file(paste0(contrast,".csv")),check.names=FALSE)
  cbind(data.frame(contrast=contrast),u[u$Gene%in%genes,c("Gene","logFC","AveExpr","P.Value","adj.P.Val")])
 })
 kv(d2,"Geo_author")
 # Do not parse panel counts as a matrix of normalized measurements.
 path<-file("Raw_Counts_After_Probe_QC_AD_CU-AP_Only.xlsx")
 x<-as.data.frame(readxl::read_excel(path,col_types="text",.name_repair="minimal"))
 ai<-match(d$sample,names(x));stopifnot(!anyNA(ai))
 gr<-x[[1]][-(1:14)]
 b<-vapply(ai,function(i)as.numeric(x[[i]][-(1:14)]),numeric(length(gr)))
 rownames(b)<-gr;colnames(b)<-d$sample
 stopifnot(all(is.finite(b)),min(b)>=0,all(gr!=""))
 neg<-grepl("^NegProbe",gr);stopifnot(sum(neg)>1)
 mu<-rowMeans(sweep(b,2,a$area,"/"))
 thr<-unname(quantile(mu[neg],.75));ok<-mu>thr & !neg
 q3<-apply(b[!neg,,drop=FALSE],2,quantile,.75)
 print(c(dim(x),sum(neg),sum(ok),length(gs),sum(gr[ok]%in%gs)))
 print(setdiff(gs,gr[ok])[1:4]);print(setdiff(gr[ok],gs)[1:4])
 V<-b[match(gs,gr),];dep<-colSums(V)
 vv<-log2(sweep(V+.5,2,dep+1,"/")*1e6)
 delta<-t(vv)-as.matrix(a[gs])
 stopifnot(all(rowSums(table(d$donor,d$batch)>0)==1),setequal(gr[ok],gs))
 # The processed data differ by a gene-specific offset within each batch.
 # Confirm that all within-donor differences are preserved.
 offsets<-many(ord(d$batch),function(ba){
   u<-delta[as.character(d$batch)==ba,,drop=FALSE]
   err<-max(abs(sweep(u,2,colMeans(u),"-")))
   stopifnot(err<1e-7)
   data.frame(batch=ba,genes=ncol(u),max_centered_error=round(err,10),HAAO_raw_minus_author=mean(u[,"HAAO"]),NAMPT_raw_minus_author=mean(u[,"NAMPT"]))
 })
 kv(offsets,"Geo_batch")
 k<-match(genes,gr)
 kv(data.frame(gene=genes,assayed=!is.na(k),mean_per_area=mu[k],neg_q75=thr,ratio=mu[k]/thr,pass=genes%in%gs,AOI_total=ncol(b),AOI_nonzero=rowSums(b[k,]>0),AOI_above_neg75=rowSums(sweep(b[k,],2,apply(b[neg,],2,quantile,.75),">"))),"Geo_background")
 info<-data.frame(sample=d$sample,q3=q3,lib=dep,total=colSums(b),n_features=sum(ok),n_input=nrow(b),n_neg=sum(neg),neg_mean=colMeans(b[neg,]),neg_q75=apply(b[neg,],2,quantile,.75))
 kv(cbind(info,sel(b)),"Geo_raw")
}



# ----- 03  cortex -----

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


# ----- 04  dcc -----

# Independent DCC measurements for the six focal genes.
dccRead<-function(dr){
 path<-file.path(dr,"GSE306381_RAW.tar");ids<-utils::untar(path,list=TRUE,tar="internal")
 ids<-ids[grepl("^GSM[0-9]+_DSP[.A-Za-z0-9]+[.]dcc[.]gz$",ids)]
 stopifnot(length(ids)==270)
 tmp<-tempfile("dcc");dir.create(tmp);on.exit(unlink(tmp))
 on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
 utils::untar(path,files=ids,exdir=tmp,tar="internal")
 pkg<-jsonlite::fromJSON(paste(readgz(file.path(dr,"GSE306381_Hs_R_NGS_WTA_v1.0.pkc.gz")),collapse="\n"))$Targets
 pp<-pkg$Probes[match(index,pkg$DisplayName)]
 rts<-vapply(pp,function(p)p$RTS_ID,character(1));stopifnot(!anyNA(rts))
 d<-many(ids,function(n){
  t<-readgz(file.path(tmp,n))
  sample<-sub("^ID,","",t[startsWith(t,"ID,")]);c0<-t[startsWith(t,"RTS")]
  v<-as.numeric(sub(".*,","",c0[match(rts,sub(",.*","",c0))]))
  cbind(data.frame(gsm=sub("_.*","",n),sample=sample),as.data.frame(as.list(setNames(v,index))))
 })
 stopifnot(!anyDuplicated(d$sample))
 kv(d,"Geo_probe_counts")
}
panelRead<-function(dr){
 paths<-list.files(dr,"^GSM[0-9]+_Panorama_.*segmentation_counts[.]txt[.]gz$",full.names=TRUE)
 if(length(paths)==0){
  ar<-file.path(dr,"GSE325911_RAW.tar");n<-utils::untar(ar,list=TRUE,tar="internal")
  n<-n[grepl("^GSM[0-9]+_Panorama_[A-Za-z0-9_.-]+segmentation_counts[.]txt[.]gz$",n)]
  tmp<-tempfile("panel");dir.create(tmp);on.exit(unlink(tmp,recursive=TRUE))
  utils::untar(ar,files=n,exdir=tmp,tar="internal")
  paths<-file.path(tmp,n)
 }
 stopifnot(length(paths)==16)
 pp<-many(sort(paths,method="radix"),function(p){
   l<-readgz(p);stopifnot(startsWith(l[1],"gene\t"));f<-sub("\t.*","",l[-1])
   data.frame(sample=sub("_.*","",basename(p)),gene=f,cells=length(strsplit(l[1],"\t")[[1]])-1,control=startsWith(f,"FP_"),in_panel=f%in%genes)
 })
 kv(pp,"Targeted_coverage")
}


# ----- 05  nuc -----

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
 kv(cbind(d0,sel(sums)),"Nuclei_counts")
 kv(cbind(d0,sel(hit)),"Nuclei_positive")
 kv(data.frame(gene=genes,ensembl=eg[match(genes,g)],rows=sapply(genes,function(q)sum(g==q))),"Nuclei_features")
}


# ----- 06  check -----

# Public file cache, optional data extraction, and fidelity checks. No network needed for offline mode.
rawcheck<-function(){
 mode<-Sys.getenv("AD9_507_MODE","offline")
 stopifnot(mode%in%c("offline","external","download","full"))
 if(mode=="offline")return(invisible(NULL))
 dr<-Sys.getenv("AD9_507_RAW",file.path(proj,"Originals"))
 dir.create(dr,recursive=TRUE,showWarnings=FALSE)
 op<-oldto<-options(timeout=max(getOption("timeout"),10800));on.exit(options(oldto),add=TRUE);on.exit(options(op))
 mf<-rd("Downloads")
 if(mode=="external")mf<-mf[mf$included=="yes",]
 stopifnot(!anyDuplicated(mf$file),all(grepl("^[A-Za-z0-9_.-]+$",mf$file)),
    all(grepl("^https://(ftp.ncbi.nlm.nih.gov/|zenodo.org/api/records/16947475/files/|hgdownload.soe.ucsc.edu/)",mf$url)))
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
 for(m in c("edgeR","readxl","jsonlite",if(mode=="full") "hdf5r"))if(!requireNamespace(m,quietly=TRUE))stop("Missing ",m)
 dir.create(cache,recursive=TRUE,showWarnings=FALSE)
 message("Rebuilding GSE226901 and GeoMx data")
 readCortex(dr);readGeo(dr);invisible(gc())
 dccRead(dr);invisible(gc())
 if(mode=="full"){
   message("Checking targeted panel and aggregating 122,606 nuclei")
   panelRead(dr);readNuc(dr)
 }
 fi<-list.files(cache,pattern="[.]csv$")
 stopifnot(length(fi)==if(mode=="full")14L else 10L)
 ok<-vapply(fi,function(k){
  rf<-function(p)read.csv(file.path(p,k),check.names=FALSE,na.strings=c("","NA"))
  isTRUE(all.equal(rf(I),rf(cache),tolerance=1e-7))
 },logical(1))
 put(data.frame(file=fi,matches=ok),"Derived_check",audit)
 writeLines(capture.output(sessionInfo()),file.path(audit,"Upstream_session.txt"))
 if(!all(ok))stop("Derived data differ from archived inputs. See Derived_check.csv.")
}
rawcheck()


# ----- 07  stats -----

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



# ----- 08  analysis -----

# 01-06. Eligibility, background and donor-level input.
A<-rd("Geo_processed");B<-rd("Geo_raw");C<-rd("LCM_counts");raw<-rd("Geo_probe_counts")
N<-rd("Nuclei_counts");D<-rd("Nuclei_positive");gflow<-rd("Geo_sample_flow");f<-rd("Geo_background")
k<-rd("Targeted_coverage");cx<-rd("LCM_features")
stopifnot(!anyDuplicated(names(N)),!anyDuplicated(names(D)),identical(A$sample,B$sample),identical(N$donor,D$donor),identical(N$type,D$type),
 all(A$zone==A$author_zone),all(A$dx==ifelse(A$author_dx=="AD","AD","CU-AP")),all(A$area==A$area_a),
 nrow(A)==215,nrow(B)==215,nrow(raw)==270,nrow(C)==48,sum(N$n)==122606,nrow(N)==105,sum(N$n[N$type=="Mic"])==3982)
stopifnot(!any(k$gene%in%index))
x<-raw[match(A$sample,raw$sample),index];x[is.na(x)]<-0
stopifnot(all(B$HAAO==x$HAAO),all(B$NAMPT==x$NAMPT))
dd<-many(1:3,function(b)many(index,function(g){
  j<-A$batch==b
  data.frame(batch=b,gene=g,n=sum(j),agree=sum(x[j,g]==B[j,g]),mismatch=sum(x[j,g]!=B[j,g]),raw_missing=sum(is.na(raw[match(A$sample[j],raw$sample),g])))
}))
put(dd,"01_Probe_audit")
f$LCM_present<-f$gene%in%cx$gene;f$LCM_pass<-f$gene%in%cx$gene[cx$above]
f$nucleus_present<-f$gene%in%rd("Nuclei_features")$gene[rd("Nuclei_features")$rows==1]
f$targeted_observed<-f$gene%in%k$gene
put(f,"02_Feature_eligibility")
aux<-many(ord(k$sample),function(j){u<-k[k$sample==j,];data.frame(sample=j,n_cells=u$cells[1],listed_rows=nrow(u),matched=sum(u$gene%in%index),shared_controls=paste(intersect(ctrl,u$gene),collapse="|"))})
put(aux,"03_Targeted_screen")
C0<-C;C[genes]<-lg(C[genes]/(C$depth*C$tmm)*1e6)
A0<-A
U<-list(GeoMx=subset(A,dx=="AD"),LCM=subset(C,dx=="AD"),CU_AP=subset(A,dx=="CU-AP"))
studies<-names(U)[1:2]
flow<-many(names(U),function(s){
 a<-U[[s]];many(ord(a$donor),function(i){
 u<-a[a$donor==i,];data.frame(study=s,donor=i,dx=u$dx[1],apoe=ifelse(u$apoe[1]=="43","34",u$apoe[1]),sex=u$sex[1],
    A=sum(u$zone=="A"),PP=sum(u$zone=="PP"),P=sum(u$zone=="P"),NFT=sum(u$zone=="NFT"),triplet=all(arms%in%u$zone))
 })
})
put(flow,"04_Donor_flow");print(aggregate(cbind(A,PP,P,triplet)~study,flow,sum))
U<-lapply(U,program)
cov0<-many(studies,function(s)coverage(U[[s]],s));put(cov0,"05_Set_coverage")
outcome<-c(met,ctrl,sig,"Salvage_minus_Kyn")
means<-many(names(U),function(s){
 a<-U[[s]];z<-aggregate(a[outcome],a[c("donor","zone")],mean)
 cbind(data.frame(study=s,complete=z$donor%in%flow$donor[flow$study==s&flow$triplet]),z)
})
put(means,"06_Zone_means")
# 07-10. Prespecified HAAO spatial comparisons.
S<-lapply(U,Fsmall)
stopifnot(identical(as.integer(sapply(S,nrow)),c(18L,10L,7L)))
profile<-many(names(S),function(s){
 m<-S[[s]];cbind(data.frame(study=s,donor=rownames(m)),as.data.frame(m),as.data.frame(lapply(names(cmp),function(k)mc(m,k)),col.names=names(cmp)))
})
names(profile)[6:8]<-names(cmp)
put(profile,"07_HAAO_donor_differences")
contrast<-function(a,s,g,k){m<-Fsmall(a,g);d<-mc(m,k);cbind(data.frame(study=s,term=g,contrast=k),paired(d))}
main0<-bh(many(studies,function(s)many(names(cmp),function(k)contrast(U[[s]],s,"HAAO",k))))
put(main0,"08_HAAO_primary");print(main0[,c(1,3:7,10,11,16,17)])
ord0<-bh(many(studies,function(s)cbind(data.frame(study=s),pageT(S[[s]]))))
put(ord0,"09_HAAO_order");print(ord0)
extra0<-bh(many(names(cmp),function(k)contrast(U$CU_AP,"CU_AP","HAAO",k)))
put(extra0,"10_CU_AP")
# 11-14. Display every eligible branch gene and all eligible functional scores.
other<-function(g,s){
 u<-U[[s]]
 if(!usable(u[[g]]))return(NULL)
 if(g%in%met && s=="LCM" && !g%in%cx$gene[cx$above])return(NULL)
 fam<-if(g%in%met)"metabolic"else if(g%in%ctrl)"positive_controls"else if(g%in%c("Kyn","Salvage_minus_Kyn"))"branch"else"program"
 many(names(cmp),function(j)cbind(data.frame(family=fam),contrast(u,s,g,j)))
}
v<-many(studies,function(s)many(setdiff(outcome,"HAAO"),function(g)other(g,s)))
v$family_id<-paste(v$family,ifelse(v$contrast=="P_A","endpoint","adjacent"),sep="_")
v<-withinBH(v,v$family_id)
put(subset(v,family=="metabolic"),"11_Metabolic_genes")
put(subset(v,family%in%c("program","branch")),"12_Programs")
put(subset(v,family=="positive_controls"),"13_Response_controls")
print(subset(v,contrast=="P_A"& (term%in%c(index,"Lysosome","MSR1","TREM2","Kyn","Salvage_minus_Kyn")|q<.05),select=c(study,term,n,plus,mean,p,q)))
put(rd("Geo_author"),"14_Author_mixed_diagnoses")



# ----- 09  cells -----

# Count-matched individual comparisons for each cell type.
cpm<-as.data.frame(N[genes]/(N$lib*N$tmm)*1e6)
h<-as.data.frame(D[genes]/D$n*100)
nad<-N$path=="A+T+";alln<-rep(TRUE,nrow(N))
gshow<-c(index,"NADSYN1",ctrl,"AIF1","P2RY12","GFAP","SLC1A2","MBP","SNAP25","RBFOX3")
cellflow<-N[1:8];cellflow$eligible<-N$n>=20
put(cellflow,"15_Nucleus_flow")
cellprofile<-many(c("AD","All"),function(dx){
 ids<-if(dx=="AD")nad else alln
 many(c("Mic",classes),function(t){
  i<-ids & N$type==t
  many(gshow,function(g)data.frame(cohort=dx,type=t,gene=g,donors=sum(i),nuclei=sum(N$n[i]),positive=sum(D[[g]][i]),detected_pct=100*sum(D[[g]][i])/sum(N$n[i]),
    total=sum(N[[g]][i]),median_CPM=median(cpm[[g]][i]),median_pct=median(h[[g]][i]),nonzero=sum(N[[g]][i]>0)))
 })
})
put(cellprofile,"16_Cell_distribution")
cellwide<-function(y,include=nad,min_n=20,cols=classes[1:5]){
 a<-data.frame(donor=N$donor,zone=N$type,val=y)
 Fsmall(a[include&N$n>=min_n,],"val",c("Mic",cols))
}
celltest<-function(y,include=nad,min_n=20,cols=classes[1:5]){
 w<-cellwide(y,include,min_n,cols)
 d0<-w[,1]-rowMeans(w[,-1,drop=FALSE])
 cbind(data.frame(avg_Mic=mean(w[,1]),avg_comparator=mean(rowMeans(w[,-1,drop=FALSE]))),paired(d0))
}
ctdat<-many(gshow,function(g){
 w<-cellwide(lg(cpm[[g]]),alln)
 data.frame(gene=g,donor=rownames(w),path=N$path[match(rownames(w),N$donor)],w,equal_other=rowMeans(w[,-1]),diff=w[,1]-rowMeans(w[,-1]))
})
put(ctdat,"17_Mic_vs_five_individuals")
cgenes<-c(index,"NADSYN1")
ctest<-bh(many(cgenes,function(g)cbind(data.frame(gene=g),celltest(lg(cpm[[g]])))))
put(ctest,"18_Mic_vs_five_AD");print(ctest[,c("gene","n","plus","mean","lo","hi","p","q")])
each<-many(cgenes,function(g)many(classes,function(tt){
 cbind(data.frame(gene=g,vs=tt),celltest(lg(cpm[[g]]),cols=tt))
}))
each<-withinBH(each,each$gene);each$q_all42<-p.adjust(each$p,"BH")
put(each,"19_Mic_pairwise_AD");print(subset(each,gene%in%c("HAAO","KYNU"),select=c(gene,vs,n,plus,mean,p,q,q_all42)))
cellrob<-many(cgenes,function(g){
 u<-list(TMM_log=lg(cpm[[g]]),TMM_0.1=log2(cpm[[g]]+.1),raw_log=lg(N[[g]]*1e6/N$lib),per100=N[[g]]*100/N$n,detected_pct=h[[g]],min50=lg(cpm[[g]]),min100=lg(cpm[[g]]),All15=lg(cpm[[g]]),Apos_Tneg=lg(cpm[[g]]))
 many(names(u),function(m){
  i<-if(m=="All15")alln else if(m=="Apos_Tneg")N$path=="A+T-" else nad
  lim<-switch(m,min50=50,min100=100,20)
  cbind(data.frame(gene=g,method=m),celltest(u[[m]],i,lim))
 })
})
cellrob<-withinBH(cellrob,cellrob$method)
put(cellrob,"20_Cell_sensitivity")
# Does enrichment in microglia differ by pathology status among amyloid-positive people?
path0<-bh(many(cgenes,function(g){
 t<-ctdat[ctdat$gene==g,]
 cbind(data.frame(gene=g),between(t$diff[t$path=="A+T+"],t$diff[t$path=="A+T-"]))
}))
put(path0,"21_Enrichment_AT_difference")



# ----- 10  rob -----

# Spatial robustness. Ordering tests for each secondary metabolic target, separate family.
vMet<-v[v$family=="metabolic",]
vMet$q_all66<-p.adjust(vMet$p,"BH")
alltargets<-rbind(main0[c("study","term","contrast","p")],vMet[c("study","term","contrast","p")])
alltargets$q_all72<-p.adjust(alltargets$p,"BH")
alltargets$q_endpoint24<-NA_real_;ip0<-alltargets$contrast=="P_A"
alltargets$q_endpoint24[ip0]<-p.adjust(alltargets$p[ip0],"BH")
put(alltargets,"22_Broader_families")
ord1<-bh(many(which(vMet$contrast=="P_A"),function(j){
 g<-vMet$term[j];s<-vMet$study[j];M<-Fsmall(U[[s]],g)
 cbind(data.frame(study=s,term=g),pageT(M))
}))
put(ord1,"23_Secondary_order")
# Compare markers using equal-weight reference scores. Log differences are ratios of relative abundance.
focus<-c(index,"NADSYN1","Kyn","Salvage_minus_Kyn","TREM2","MSR1","Lysosome")
md<-many(studies,function(s){
 a<-U[[s]]
 many(focus,function(g){
 if(!usable(a[[g]]))return(NULL)
 mm<-Fsmall(a,g);z1<-mc(mm,"P_A")
 many(c("Myeloid","Homeo"),function(ref){
  mr<-Fsmall(a,ref);stopifnot(identical(rownames(mm),rownames(mr)))
  dm<-mc(mr,"P_A")
  fit<-lm(z1~dm);sf<-summary(fit)
  # The intercept is extrapolative when the covariate changes in the same direction for every donor.
  cbind(data.frame(study=s,gene=g,reference=ref,raw_mean=mean(z1),marker_shift=mean(dm),r=cor(z1,dm),support_zero=min(dm)<=0&max(dm)>=0,intercept=coef(fit)[1],intercept_p=sf$coefficients[1,4]),paired(z1-dm))
 })
 })
})
md<-withinBH(md,md$reference);put(md,"24_Marker_relative")
sc0<-many(c(index,"NADSYN1","TREM2","MSR1"),function(g){
  s<-C0$dx=="AD";u<-C0[s,];w<-u[[g]]/(u$depth*u$tmm)*1e6
  alt<-list(primary=lg(w),log01=log2(w+.1),log1=log2(w+1),CPM=lg(u[[g]]/u$depth*1e6),filtered=lg(u[[g]]/u$filtered_eff*1e6),
    logCPM_reference=lg(w)-rowMeans(lg(u[pan$Ref]/(u$depth*u$tmm)*1e6)),linear=w)
  many(names(alt),function(k){
    u$y<-alt[[k]];M<-Fsmall(u,"y")
    cbind(data.frame(term=g,scale=k),paired(mc(M,"P_A")))
  })
})
put(sc0,"25_LCM_scales")
# Positive counts and paired expressions in each anatomical context, including the tangle region.
explore<-c(index,"NADSYN1","Kyn","TREM2","MSR1","Myeloid")
nft<-many(explore,function(g){
 u<-U$LCM;M<-Fsmall(u,g,c("A","PP","P","NFT"))
 many(c("P","PP","A"),function(j)cbind(data.frame(term=g,contrast=paste0(j,"_NFT")),paired(M[,j]-M[,"NFT"])))
})
put(bh(nft),"26_Tangle_comparisons")
s0<-many(explore,function(g){
 a<-program(C);x<-a[[g]][a$zone=="A"];y<-a[[g]][a$zone=="CTRL"]
 cbind(data.frame(term=g),between(x,y))
})
put(bh(s0),"27_Distant_vs_controls")
# Test whether removal of any member of Kyn changes the interpretation.
k0<-many(c("none",pan$Kyn),function(o){
 u<-U$LCM;kset<-setdiff(pan$Kyn,o)
 u$score<-rowMeans(u[kset]);d<-mc(Fsmall(u,"score"),"P_A")
 cbind(data.frame(omitted=o),paired(d))
})
put(k0,"28_Kyn_omissions")
pnl<-many(c(index,"NADSYN1","MSR1","TREM2","Kyn","Myeloid","Lysosome"),function(g){
 w<-Fsmall(U$LCM,g,c(arms,"NFT"))
 tmp<-data.frame(donor=rownames(w),gene=g,w,delta=w[,"P"]-w[,"A"],PP_A=w[,"PP"]-w[,"A"],P_PP=w[,"P"]-w[,"PP"])
 tmp
})
put(pnl,"29_LCM_donor_profiles")
ag<-many(c("HAAO","NAMPT","MSR1","TREM2","NADSYN1"),function(g){
 a<-A;ok<-a$dx=="AD";j<-B[[g]]
 a$voom<-log2((j+.5)/(B$lib+1)*1e6)
 a$q3<-log2((j+.5)/(B$q3+.5));a$bg<-log2((j+.5)/(B$neg_mean+.5))
 a$area_log<-log2((j+.5)/a$area*1e6)
 a$depth<-B$lib;a$count<-j
 a<-a[ok,]
 dm<-mc(Fsmall(a,g),"P_A")
 cases<-list(author=dm,median=mc(Fsmall(a,g,arms,median),"P_A"),reconstructed=mc(Fsmall(a,"voom"),"P_A"),Q3=mc(Fsmall(a,"q3"),"P_A"),
   negprobe=mc(Fsmall(a,"bg"),"P_A"),area=mc(Fsmall(a,"area_log"),"P_A"))
 z<-aggregate(a[c("count","depth")],a[c("donor","zone")],sum);z$y<-log2((z$count+.5)/(z$depth+1)*1e6)
 cases$pooled<-mc(Fsmall(z,"y"),"P_A")
 uq<-table(a$donor,a$zone);ids<-rownames(uq)[apply(uq>=2,1,all)]
 cases$min2<-dm[names(dm)%in%ids]
 stopifnot(max(abs(dm-cases$reconstructed))<1e-7)
 many(names(cases),function(k)cbind(data.frame(gene=g,method=k),paired(cases[[k]])))
})
put(ag,"30_GeoMx_scales")
# Use matching donor, slide and original ROI string only for contact versus periplaque.
a<-U$GeoMx
ix<-c("donor","slide","roi");stopifnot(!anyDuplicated(a[c(ix,"zone")]))
roi<-merge(a[a$zone=="P",],a[a$zone=="PP",],by=ix,suffixes=c("_P","_PP"))
rgs<-c("HAAO","NAMPT","NADSYN1",ctrl,"Lysosome","Myeloid")
rfit<-bh(many(rgs,function(g){
 d<-roi[[paste0(g,"_P")]]-roi[[paste0(g,"_PP")]]
 cbind(data.frame(term=g,n_roi=length(d)),paired(as.numeric(tapply(d,roi$donor,mean))))
}))
put(rfit,"31_Same_ROI")
rpr<-roi[c(ix,"sample_P","sample_PP")]
for(g in rgs)rpr[[g]]<-roi[[paste0(g,"_P")]]-roi[[paste0(g,"_PP")]]
put(rpr,"32_Matched_segments")
# Independent donor contrast for diagnosis. The exact null assumes exchangeable spatial differences.
id25<-combn(25,7)
diagT<-bh(many(rgs,function(g){
 x1<-mc(Fsmall(U$GeoMx,g),"P_A");y1<-mc(Fsmall(U$CU_AP,g),"P_A")
 # Reuse the allocations across outcomes.
 if(length(x1)!=18||length(y1)!=7)stop("Check donor flow")
 v0<-c(x1,y1)
 r<-mean(x1)-mean(y1)
 id<-id25
 sums<-colSums(matrix(v0[id],7))
 cbind(data.frame(term=g,nAD=18,nCU=7,meanAD=mean(x1),meanCU=mean(y1),difference=r,assignments=length(sums),p=mean(abs((sum(v0)-sums)/18-sums/7)>=abs(r)-1e-10)))
}))
put(diagT,"33_Diagnosis_difference")
# Spatially linked controls and detailed leave-one-donor-out analysis.
loo0<-many(studies,function(s)many(focus,function(g){
 u<-U[[s]];if(!usable(u[[g]]))return(NULL)
 m<-Fsmall(u,g);d<-mc(m,"P_A")
 many(seq_along(d),function(j)cbind(data.frame(study=s,term=g,removed=rownames(m)[j]),paired(d[-j])))
}))
put(loo0,"34_Leave_one_donor")
ctrls<-many(studies,function(s){
 u<-U[[s]];many(c("HAAO","NAMPT","KYNU","NADSYN1"),function(g){
 if(!usable(u[[g]]))return(NULL)
 d1<-mc(Fsmall(u,g),"P_A")
 many(c("Myeloid","Lysosome","TREM2","MSR1"),function(m){
 d2<-mc(Fsmall(u,m),"P_A")
 co<-cor.test(d1,d2,method="spearman",exact=TRUE)
 data.frame(study=s,gene=g,program=m,n=length(d1),spearman=unname(co$estimate),p=co$p.value)
 })
 })
})
put(bh(ctrls),"35_Spatial_correlation")
dep<-many(c("HAAO","KYNU","NAMPT","NADSYN1"),function(g){
 q<-C0;many(ord(q$zone),function(j){
 m<-q$zone==j;r<-q[[g]][m]
 data.frame(term=g,zone=j,n=sum(m),positive=sum(r>0),median_count=median(r),minimum=min(r),maximum=max(r),median_TMM_CPM=median(r/(q$depth[m]*q$tmm[m])*1e6))
 })
})
put(dep,"36_LCM_detection")



# ----- 11  extra -----

# Broader multiplicity and outcome-selection checks.
cxall<-bh(many(met,function(g)cbind(data.frame(gene=g),celltest(lg(cpm[[g]])))))
cxall$q_six<-NA_real_;i<-cxall$gene%in%index;cxall$q_six[i]<-p.adjust(cxall$p[i],"BH")
put(cxall,"37_Full_cell_panel")
# Decompose normalization shifts into transcript and denominator components, relative to area.
t<-A;in0<-t$dx=="AD";t$depth<-log2((B$lib+1)/t$area_a);t$negative<-log2((B$neg_mean+.5)/t$area_a)
t$q3<-log2((B$q3+.5)/t$area_a);t$logarea<-log2(t$area_a)
t$HAAO_area<-log2((B$HAAO+.5)/t$area_a);t$NAMPT_area<-log2((B$NAMPT+.5)/t$area_a)
t$HAAO_count<-log2(B$HAAO+.5);t$NAMPT_count<-log2(B$NAMPT+.5)
shift<-bh(many(c("logarea","depth","negative","q3","HAAO_area","NAMPT_area","HAAO_count","NAMPT_count"),function(y){
 m<-Fsmall(t[in0,],y)
 cbind(data.frame(term=y),paired(mc(m,"P_A")))
}))
put(shift,"38_Area_and_background")
# Clinical subgroup summaries with no hypothesis tests or enrichment claims.
strata0<-many(studies,function(s)many(c("HAAO","KYNU","NADSYN1","NAMPT"),function(g){
 a<-U[[s]];if(!usable(a[[g]]))return(NULL)
 m<-Fsmall(a,g);d<-mc(m,"P_A");info<-flow[flow$study==s,];info<-info[match(names(d),info$donor),]
 if(s=="GeoMx")info$batch<-a$batch[match(names(d),a$donor)]
 many(c("apoe","sex",if(s=="GeoMx")"batch"),function(j)many(ord(info[[j]]),function(v){
 r<-d[info[[j]]==v];data.frame(study=s,gene=g,variable=j,level=v,n=length(r),above=sum(r>0),mean=mean(r),median=median(r))
 }))
}))
put(strata0,"39_Strata_descriptive")
# Cell-class expression enrichment when all six comparison types are present at 20 nuclei or more.
cell6<-bh(many(cgenes,function(g)cbind(data.frame(gene=g),celltest(lg(cpm[[g]]),cols=classes))))
put(cell6,"40_Six_class_check")
# Leave-one-out exact P values are robustness summaries, not a fresh set of discoveries.
qs<-many(cgenes,function(g){
 w<-cellwide(lg(cpm[[g]]));d<-w[,1]-rowMeans(w[,-1])
 many(seq_along(d),function(i)cbind(data.frame(gene=g,omitted=rownames(w)[i]),paired(d[-i])))
})
put(qs,"41_Cell_leave_one_out")
# Direction-only tests.
dt<-rbind(data.frame(source="spatial",study=main0$study[main0$contrast=="P_A"],term="HAAO",main0[main0$contrast=="P_A",c("plus","minus")]),
 data.frame(source="secondary",study=vMet$study[vMet$contrast=="P_A"],term=vMet$term[vMet$contrast=="P_A"],vMet[vMet$contrast=="P_A",c("plus","minus")]),
 data.frame(source="cell",study="Nucleus",term=ctest$gene,ctest[c("plus","minus")]))
dt$p<-mapply(function(k,u)if(k+u==0)1 else binom.test(k,k+u)$p.value,dt$plus,dt$minus)
put(withinBH(dt,dt$source),"42_Direction_only")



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
 boxg(x,y,w,h,dive(r,limit));tx(x,y,if(round(r,dig)==0)sprintf(paste0("%.",dig,"f"),0)else fmt(r,dig),10.6,if(abs(r)>.66*limit)"white"else ink,.5,2)
}
alpha1<-function(x,a=.6)grDevices::adjustcolor(x,alpha.f=a)
codeq<-function(v)ifelse(v<1e-4,formatC(v,format="e",digits=1),sprintf("%.4f",v))
axis1<-function(f,t,b,cuts){
 for(k in cuts){ln(f(k),b,f(k),t,if(k==0)muted else faint,1,if(k==0)2 else 1);tx(f(k),b-1.55,sprintf("%.1f",k),10,muted)}
}


# ----- 13  f1 -----

# Spatial gradients, paired contrasts and contribution of each branch gene.
res7<-function(id){
 p<-list.files(O,pattern=sprintf("^%02d_",id),full.names=TRUE)
 stopifnot(length(p)==1)
 read.csv(p,check.names=FALSE,na.strings=c("","NA"))
}
topg<-c("AFMID","KMO","KYNU","HAAO","QPRT","NAMPT","NADSYN1")
geneCol<-function(g)ifelse(g=="HAAO",teal,ifelse(g=="KYNU",rust,ink))
note7<-function(x,y,s)tx(x,y,s,10.4,muted,0)
key7<-function(x,y,s,co){dot(x,y,co,1.02);tx(x+1.3,y,s,10.4,co,0,2)}
fig1<-function(){
 pr<-res7(7);tt<-res7(8)
 for(i in 1:2){
   s<-c("GeoMx","LCM")[i];x<-(i-1)*50
   m<-as.matrix(pr[pr$study==s,arms])
   mark(x+1,97.7,letters[i],c("HAAO in hippocampal microglial segments","HAAO in superior temporal gyrus tissue")[i])
   note7(x+1.2,93.9,c("GeoMx   ·   18 AD donors   ·   processed log₂ expression","Microdissection   ·   10 AD donors   ·   log₂(CPM + 0.5)")[i])
   ticks<-if(i==1)seq(6,7.5,.5)else seq(1,2.5,.5)
   fy<-xx(74.5,90.8,if(i==1)5.72 else .62,if(i==1)7.8 else 2.8)
   xs<-x+c(8.6,24.8,41)
   for(r in ticks){ln(x+5,fy(r),x+45.9,fy(r));tx(x+4.2,fy(r),sprintf("%.1f",r),10.7,muted,1)}
   for(j in seq_len(nrow(m))){
    curve1(xs,fy(m[j,]),"#BECDD2",1.05)
    for(k in 1:3)dot(xs[k],fy(m[j,k]),"white",.82,"#94AEB8")
   }
   z<-fy(colMeans(m));curve1(xs,z,teal,3.3)
   for(k in 1:3){
    dot(xs[k],z[k],"white",1.55,teal)
    tx(xs[k]+1.2,z[k]+1.23,sprintf("%.2f",mean(m[,k])),11.5,teal,0,2)
    tx(xs[k],72.8,c("Distant","Periplaque",if(i==1)"Contact"else "Plaque core")[k],11,ink,.5,2)
   }
   r<-tt[tt$study==s & tt$contrast=="P_A",]
   tx(x+24.8,69.5,sprintf("%d/%d higher near plaques     Δ %+.3f     q = %.3f",r$plus,r$n,r$mean,r$q),11.3,teal,.5,2)
 }
 ln(49.9,68.7,49.9,99);lineH(67.1)
 mark(1,64.4,"c","Plaque core minus distant tissue in each donor")
 note7(1.2,60.9,"Temporal cortex    ·    Δ log₂(CPM + 0.5)    ·    blue, lower    /    rust, higher")
 z<-res7(29);don<-paste0("AD",1:10);xseq<-seq(12.6,54.4,length.out=10)
 for(i in 1:10)tx(xseq[i],57.7,don[i],9.45,muted)
 for(i in 1:7){
  g<-topg[i];y<-54.5-(i-1)*3.33;u<-z[z$gene==g,];d<-u$delta[match(don,u$donor)]
  tx(1.2,y,g,10.6,geneCol(g),0,if(g%in%c("HAAO","KYNU"))4 else 3)
  for(j in 1:10)tile(xseq[j],y,4.46,3.10,d[j],2.6,1)
 }
 ln(58.1,33,58.1,65.4)
 mark(59.4,64.4,"d","Mean paired differences")
 note7(59.7,60.9,"Estimates and 95% intervals")
 tx(96.1,57.7,"BH q",10,muted,.5,2)
 u<-res7(11);r<-rbind(tt[tt$study=="LCM"&tt$contrast=="P_A",],u[u$study=="LCM"&u$contrast=="P_A",names(tt)])
 xf<-xx(60,91,-.68,2.02)
 for(j in c(-.5,0,.5,1,1.5,2)){
   ln(xf(j),33.1,xf(j),56,if(j==0)muted else faint,1,if(j==0)2 else 1)
   tx(xf(j),31.6,as.character(j),9.8,muted)
 }
 for(i in 1:7){
  g<-topg[i];a<-r[r$term==g,];co<-if(g=="HAAO")teal else if(a$q<.05)rust else blue
  y<-54.5-(i-1)*3.33
  ln(xf(a$lo),y,xf(a$hi),y,co,2.35);dot(xf(a$mean),y,co,1.1)
  tx(96.1,y,sprintf("%.3f",a$q),10.7,co,.5,if(a$q<.05)2 else 1)
 }
 note7(1.2,31.25,"Values are rounded to one decimal. Columns retain donor identifiers.")
 lineH(29.35);ln(52.2,1.4,52.2,28.5)
 mark(1,26.8,"e","Plaque-associated responses")
 key7(2.1,23.4,"Hippocampus",teal);key7(19.0,23.4,"Temporal cortex",rust)
 tx(49.8,23.4,"Δ log₂",10.5,muted,1)
 z<-rbind(res7(12),res7(13));z<-z[z$contrast=="P_A",];f<-xx(14.9,49.3,-.15,3.17)
 axis1(f,20.9,3.85,c(0,1,2,3))
 for(i in 1:6){
   g<-c("MSR1","TREM2","SPP1","APOE","Recognition","Lysosome")[i];y<-19.5-(i-1)*2.85
   tx(1.25,y,g,10.9,ink,0,if(i<=4)3 else 1)
   a<-z[z$term==g,];b<-a$mean[match(c("GeoMx","LCM"),a$study)]
   ln(f(b[1]),y,f(b[2]),y,faint2,2.4)
   dot(f(b[1]),y,teal,1.15);pt(f(b[2]),y,rust,1.34,18)
 }
 mark(53.5,26.8,"f","Kynurenine score after gene omission")
 note7(53.6,23.4,"Temporal cortex    ·    mean paired difference")
 z<-res7(28);f<-xx(68.7,94,0,.41);axis1(f,20.9,3.85,c(0,.1,.2,.3,.4))
 for(i in 1:6){
   y<-19.5-(i-1)*2.85;g<-z$omitted[i];co<-if(i==1)ink else if(g=="KYNU")rust else teal
   tx(53.6,y,if(i==1)"All five genes"else paste("Omit",g),10.6,co,0,if(g=="KYNU"||i==1)2 else 1)
   ln(f(0),y,f(z$mean[i]),y,co,2.7);dot(f(z$mean[i]),y,co,1)
   tx(99,y,fmt(z$mean[i],3),10.5,co,1,2)
 }
}
figOut(Figs,"Figure_1_Spatial",fig1)


# ----- 14  f2 -----

# Cell type contrasts and sensitivity to the normalization reference.
fig2<-function(){
 z<-subset(res7(16),cohort=="AD" & gene%in%topg)
 mark(1,97.7,"a","Cellular distribution in prefrontal cortex")
 note7(1.1,94.1,"8 A+T+ donors    ·    area, detection    /    colour, expression z")
 ts<-c("Mic","Ast","Oli","Opc","Ex","In","End")
 yn<-seq(87.5,67, length.out=7);xn<-seq(15.8,51,length.out=7)
 for(i in 1:7){
  tx(1.1,yn[i],c("Microglia","Astrocytes","Oligodendr.","OPCs","Excitatory","Inhibitory","Endothelial")[i],10.5,if(i==1)teal else ink,0,if(i==1)2 else 1)
  ln(13.6,yn[i],53.4,yn[i],paper,1.5)
 }
 for(i in 1:7){
   u<-z[z$gene==topg[i],];u<-u[match(ts,u$type),];v<-as.numeric(scale(lg(u$median_CPM)))
   tx(xn[i],90.8,topg[i],9.7,geneCol(topg[i]),.5,if(topg[i]%in%c("KYNU","HAAO"))4 else 3)
   for(j in 1:7)if(u$detected_pct[j]>0)dot(xn[i],yn[j],"#829AA6",sqrt(u$detected_pct[j])*.73,dive(v[j],2))
 }
 for(i in 1:3){
   val<-c(1,5,10)[i];x<-c(2,8.7,15.5)[i]
   dot(x,63,muted,sqrt(val)*.73,"white");tx(x+1.7,63,paste0(val,"%"),10,muted,0)
 }
 tx(27,63,"z",10.4,muted,1,3)
 for(i in 0:100)boxg(33+.13*i,63,.15,1.1,dive((i-50)/25,2))
 for(i in 0:2)tx(30.7+8.8*i,if(i==1)61.75 else 63,c("−2","0","+2")[i+1],10,ink)
 ln(55,61,55,99)
 mark(56.3,97.7,"b","Microglial enrichment by donor")
 note7(56.5,94.1,"Microglia minus five-class mean    ·    Δ log₂(CPM + 0.5)")
 key7(63,90.9,"HAAO",teal);pt(75,90.9,rust,1.55,18);tx(76.3,90.9,"KYNU",10.4,rust,0,2)
 u<-subset(res7(17),path=="A+T+");f<-xx(63,98,-.3,6.55)
 axis1(f,89,64.8,c(0,2,4,6))
 for(i in 1:8){
  d<-paste0("N",7+i);r<-u[u$donor==d,];v<-r$diff[match(c("HAAO","KYNU"),r$gene)]
  y<-87.4-(i-1)*3.03;tx(56.5,y,d,10.3,muted,0)
  ln(f(v[1]),y,f(v[2]),y,faint2,2);dot(f(v[1]),y,teal,1.24);pt(f(v[2]),y,rust,1.55,18)
 }
 lineH(60.4);ln(55,31.8,55,59.2)
 mark(1,57.9,"c","Microglia versus five other classes")
 note7(1.1,54.3,"Mean difference and 95% interval   ·   8 AD donors")
 tx(51,54.3,"Δ log₂",10.5,muted,.5,2)
 u<-res7(18);f<-xx(12.3,46,-.95,6)
 axis1(f,52,34,c(0,2,4,6));ys<-seq(50.7,35.2,length.out=7)
 for(i in 1:7){
   y<-ys[i];g<-topg[i];r<-u[u$gene==g,];co<-geneCol(g)
   tx(1.1,y,g,10.4,co,0,if(r$q<.05)4 else 3)
   ln(f(r$lo),y,f(r$hi),y,co,2.4);dot(f(r$mean),y,co,1.08)
   tx(51,y,fmt(r$mean,2),10.5,co,.5,if(r$q<.05)2 else 1)
 }
 mark(56.3,57.9,"d","Sensitivity of enrichment to filtering")
 note7(56.5,54.5,"BH q")
 v<-res7(20);sets<-list(u,res7(37),v[v$method=="min100",],v[v$method=="All15",])
 for(j in 1:4){
  x<-68.3+8.63*(j-1);t<-sets[[j]]
  tx(x,54.5,c("7 genes","20 genes","≥100 nuclei","All 15")[j],9.55,muted,.5,2)
  for(i in 1:7){
   q<-t$q[match(topg[i],t$gene)];y<-ys[i];co<-if(q<.05)teal else if(q<.1)"#EAE0CE" else paper
   if(j==1)tx(56.5,y,topg[i],10.3,geneCol(topg[i]),0,3)
   boxg(x,y,8.35,2.35,co);tx(x,y,if(q<.001)"<0.001" else sprintf("%.3f",q),10.2,if(q<.05)"white" else ink,.5,if(q<.05)2 else 1)
  }
 }
 lineH(30.6);ln(55,1.4,55,29.6)
 mark(1,28.1,"e","Plaque contrasts relative to markers")
 key7(2,24.65,"Standard",ink);key7(15,24.65,"Myeloid",teal);key7(27,24.65,"Homeostatic",purple)
 tx(53.2,24.65,"Δ log₂",10.4,muted,1)
 t<-res7(24);f<-xx(20,53.3,-1.85,1.42)
 axis1(f,22,4,c(-1.5,-1,-.5,0,.5,1))
 for(i in 1:5){
  s<-if(i<3)"GeoMx"else "LCM";g<-c("HAAO","NAMPT","HAAO","KYNU","NAMPT")[i];y<-20-(i-1)*3.52
  tx(1.1,y,if(i<3)"Hip." else "STG",10.4,muted,0)
  tx(7.3,y,g,10.4,geneCol(g),0,4)
  a<-t[t$study==s&t$gene==g,];x<-f(c(a$raw_mean[1],a$mean[match(c("Myeloid","Homeo"),a$reference)]))
  ln(min(x),y,max(x),y,faint2,2)
  for(j in 1:3)dot(x[j],y,"white",1.38,c(ink,teal,purple)[j])
 }
 mark(56.3,28.1,"f","Hippocampal HAAO by scaling method")
 note7(56.5,24.65,"Contact minus distant    ·    mean and 95% interval")
 t<-subset(res7(30),gene=="HAAO")
 f<-xx(71.7,91.8,-.72,.47);axis1(f,22,4,c(-.6,-.3,0,.3))
 for(i in 1:5){
  k<-c("author","median","area","Q3","negprobe")[i];y<-20-(i-1)*3.52;r<-t[t$method==k,];co<-if(i>3)rust else teal
  tx(56.5,y,c("Author scale","AOI median","Per area","Upper quartile","Neg. probes")[i],10.2,ink,0)
  ln(f(r$lo),y,f(r$hi),y,co,2.35);dot(f(r$mean),y,co,1.1);tx(99,y,fmt(r$mean),10.4,co,1,2)
 }
}
figOut(Figs,"Figure_2_CellType",fig2)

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
 stopifnot(length(ids)==42,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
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
 zip_files(file.path(out,"Report","AD9_Stage5_0_7_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_7_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_7_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 42 tables. Results written to ",out)
 invisible(out)
}
  main()
})
