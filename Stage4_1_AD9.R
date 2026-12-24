# AD9 | Upstream source | AD9_Stage4_8/03_Analysis/Data/06_Previous_Analysis/Stage4_1_AD9.R
# Stage 4.1 v1.0 | 2026-12-22 | UTF-8 | R >=4.2
# 解压配套压缩包到 E:/AD9/ 即可。离线执行需 edgeR，脚本不修改既往结果。
# 若首次安装，请先设 Sys.setenv(AD9_INSTALL="1")。联网复查可设 AD9_REFRESH="1"。
# 分开分析细胞状态、疾病、共表达、年龄和小鼠分选。按供体汇总，空值不作零处理。
# source("E:/AD9/Stage4_1_AD9.R",encoding="UTF-8")
# Unpack the companion archive into E:/AD9 first, or place the ZIP beside this file.
# This project uses only public data and prior non-identifying aggregate outputs.
run41 <- function(root=Sys.getenv("AD9_ROOT","E:/AD9/")){
options0<-options(timeout=max(300,getOption("timeout")),stringsAsFactors=FALSE,scipen=4)
on.exit(options(options0))
dir.create(root,recursive=TRUE,showWarnings=FALSE)
root<-normalizePath(root,winslash="/",mustWork=TRUE)
s<-file.path(root,"AD9_Stage4_1_Source")
out<-file.path(root,"44_Stage4_1_Trp_Kyn_NAD_NAMPT_v1.0",paste0(format(Sys.time(),"%Y%m%d_%H%M%S_"),Sys.getpid()))
stopifnot(dir.create(out,recursive=TRUE))
for(d in c("Tables","Figures","QC"))dir.create(file.path(out,d))
message("Output ",out)
put<-function(x,n,d="Tables")write.csv(x,file.path(out,d,paste0(n,".csv")),row.names=FALSE,fileEncoding="UTF-8",na="NA")
path<-function(n)file.path(s,n)
rd<-function(n)read.csv(path(n),check.names=FALSE,stringsAsFactors=FALSE)
bind<-function(x)do.call(rbind,unname(x))
manifest<-read.csv(text='file,md5,bytes,origin,member_or_URL
01_Core4.csv,c98c6d1f27b9835f34a9f858318fd3cf,649,Result2_Sun_PFC_v3.2_Package.zip,Result2_v3.2/Tables/01_Core4.csv
01_Library_crosswalk.csv,92fe2e3218ca787acfbcecbdb81de901,2054,Result5_Abeta42_v3.3_Package.zip,Result5_v3.3/Tables/01_Library_crosswalk.csv
01_gene_eligibility.csv,d52f58e35c92e828d6055179b6a86890,11498,AD9_Stage2_1.zip,Human/Tables/01_gene_eligibility.csv
02_Identity.csv,3e5a1d9ef31d60c50bd5f27633e648d8,920,Result6_Microglia_v3.2_Package.zip,Result6_v3.2/Results/Share/Tables/02_Identity.csv
02_module_gate.csv,43f9b6f1eee381d18f1dcb9f98c6758e,1323,AD9_Stage2_1.zip,Human/Tables/02_module_gate.csv
04_Core4.csv,a9f7cf899af34d3709a1caa2e4ab3a8e,582,Result3_Sun_PFC_v3.2_Package.zip,Result3_v3.2/Tables/04_Core4.csv
04_primary_BH24.csv,efb1e1f18f3aab42f4c4ab02838047f0,5250,AD9_Stage2_1.zip,Human/Tables/04_primary_BH24.csv
06_Age_omnibus.csv,35451cd89edc1842e4baceec5593080a,1405,Result6_Microglia_v3.2_Package.zip,Result6_v3.2/Results/Share/Tables/06_Age_omnibus.csv
07_joint_components_BH18.csv,2bc6082ba6e1c065d3d547b6f3bb65c0,4213,AD9_Stage2_1.zip,Human/Tables/07_joint_components_BH18.csv
08_panel_paired_sign_BH18.csv,14206096423ea7f26eb5b298fbdd8950,2238,AD9_Stage2_1.zip,Human/Tables/08_panel_paired_sign_BH18.csv
09_External_contrasts.csv,0e48099878840b39e1cf43888a85bf73,3433,Result4_External_Cortex_v3.2_Package.zip,Result4_v3.2/Tables/09_External_contrasts.csv
09_Panel50_HC3_and_QL.csv,c61b61cf6052d82e87c11e35229049e2,34835,Result2_Sun_PFC_v3.2_Package.zip,Result2_v3.2/Tables/09_Panel50_HC3_and_QL.csv
14_Panel50_LM_QL.csv,481cb28c7fdc98305e9d966a2ce8dc54,11301,Result3_Sun_PFC_v3.2_Package.zip,Result3_v3.2/Tables/14_Panel50_LM_QL.csv
21_Kosoy_all.csv,ca1ab5ec0618c288ad7d484fbaf15ed7,20670,AD9_Stage2_9.zip,Results/Tables/21_Kosoy_all.csv
25_oof_state_check.csv,4d52aeb80e5bec2b7525783ebf24977e,380,AD9_Stage2_1.zip,Human/Tables/25_oof_state_check.csv
26_equal_nuclei_draws.csv,cb165982413e3269c2f9a351267d71f8,355897,AD9_Stage2_1.zip,Human/Tables/26_equal_nuclei_draws.csv
28_posthoc_lysosome_components.csv,0797b240f684c35e0afda9571ee2295d,6468,AD9_Stage2_1.zip,Human/Tables/28_posthoc_lysosome_components.csv
Donor_region_metadata.csv,13c49a5d2df89d734eaec052131804fa,3379,Result4_External_Cortex_v3.2_Package.zip,Result4_v3.2/Inputs_Stage12/Share/Donor_region_metadata.csv
GSE148822_Main_raw_counts.csv.gz,414141271d1cc8b32fd2270191684974,1458213,Result4_External_Cortex_v3.2_Package.zip,Result4_v3.2/Inputs_Stage12/GSE148822_Main_raw_counts.csv.gz
GSE160936_Main_raw_counts.csv.gz,bff09c84916659f91262eeecd234e268,1387997,Result4_External_Cortex_v3.2_Package.zip,Result4_v3.2/Inputs_Stage12/GSE160936_Main_raw_counts.csv.gz
GSE165306_model.csv.gz,9be71a92e584f8f74522ec85e5e8a012,686964,AD9_Stage2_2.zip,Results/Genome/GSE165306_model.csv.gz
GSE205803_matrix_raw.tpm.txt.gz,0411abe5d95b0590659e602dd2c06692,1992126,Result5_Abeta42_v3.3_Package.zip,Result5_v3.3/Inputs/GSE205803_matrix_raw.tpm.txt.gz
GSE229418_model.csv.gz,a823813008400a70b748441d449a423a,1065707,AD9_Stage2_2.zip,Results/Genome/GSE229418_model.csv.gz
GSE269886_raw_count_matrix.txt.gz,c3fd5b50f5d3dc09f0c03c7c57b2769b,2345438,public,https://ftp.ncbi.nlm.nih.gov/geo/series/GSE269nnn/GSE269886/suppl/GSE269886_raw_count_matrix.txt.gz
GSE269886_samples.txt,4a08ba0420523d85857f3a66f2504195,128822,public,https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269886&targ=gsm&form=text&view=full
GSE352152_raw_counts_X04_gated_microglia.txt.gz,1d2e01c86d279fd651942a5ed159a6ad,1820240,public,https://ftp.ncbi.nlm.nih.gov/geo/series/GSE352nnn/GSE352152/suppl/GSE352152_raw_counts_X04_gated_microglia.txt.gz
GSE352152_samples.txt,b8db5c9b1eac0e5c23421c3ff3ca7509,143816,public,https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352152&targ=gsm&form=text&view=full
GSE99074_HumanMicrogliaBrainCounts.txt.gz,39ec799ac35beb69fc039fc5e2cdf94b,2564392,public,https://ftp.ncbi.nlm.nih.gov/geo/series/GSE99nnn/GSE99074/suppl/GSE99074_HumanMicrogliaBrainCounts.txt.gz
GSE99074_samples.txt,2df0099f3ae9551389c3e02bd597c141,235105,public,https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE99074&targ=gsm&form=text&view=full
Panel.csv,e815f5f250b97c31bfead74e102dcbef,4028,prepared,HGNC + NCBI Gene + KEGG pathway membership
Public_arrays.rds,07cc097add3261405a5e241c940db04d,4282448,Result6_Microglia_v3.2_Package.zip,Result6_v3.2/Inputs/Public_arrays.rds
Queries.csv,278c5579c9ab573101228e13a4a6b189,3294,prepared,Stage 4.1 dated index requests
R1_branch_membership.csv,b1bebae411f3ff7277e43805306c8d82,1413,Result2_Sun_PFC_v3.2_Package.zip,Result2_v3.2/Tables/R1_branch_membership.csv
Raw_matrix_QC.csv,6a1b94e63b4644b6d321c28a50067aa2,7594,Result4_External_Cortex_v3.2_Package.zip,Result4_v3.2/Inputs_Stage12/Share/Raw_matrix_QC.csv
TMT.csv,518c985b8d1049d278b27d1344b251e6,757672,prepared,6025801_13024_2018_266_MOESM1_ESM.xlsx',check.names=FALSE)
bundle<-file.path(root,"AD9_Stage4_1.zip")
dir.create(s,showWarnings=FALSE)
for(i in seq_len(nrow(manifest))){
 f<-path(manifest$file[i])
 if(!file.exists(f)&&file.exists(bundle))unzip(bundle,files=paste0(basename(s),"/",basename(f)),exdir=root)
 if(!file.exists(f)&&manifest$origin[i]=="public"){
   dest<-tempfile(tmpdir=s)
   download.file(manifest$member_or_URL[i],dest,mode="wb",quiet=TRUE)
   if(tools::md5sum(dest)[1]==manifest$md5[i])file.rename(dest,f) else unlink(dest)
 }
}
manifest$observed<-unname(tools::md5sum(path(manifest$file)))
manifest$ok<-!is.na(manifest$observed)&manifest$observed==manifest$md5
put(manifest,"Input_checks","QC")
if(!all(manifest$ok))stop("Missing or changed source. Extract AD9_Stage4_1.zip. See QC/Input_checks.csv: ",paste(manifest$file[!manifest$ok],collapse=", "))
if(!requireNamespace("edgeR",quietly=TRUE)&&Sys.getenv("AD9_INSTALL")=="1"){
 if(!requireNamespace("BiocManager",quietly=TRUE))install.packages("BiocManager",repos="https://cloud.r-project.org")
 BiocManager::install("edgeR",update=FALSE,ask=FALSE)
}
if(!requireNamespace("edgeR",quietly=TRUE))stop("Install edgeR via BiocManager, or set Sys.setenv(AD9_INSTALL='1') before source()")
# Optional network recheck. Snapshot and analyses are never overwritten by fresh hits.
if(Sys.getenv("AD9_REFRESH")=="1"){
 qu<-rd("Queries.csv");dir.create(file.path(out,"QueryRecheck"))
 for(i in seq_len(nrow(qu))){
  newfile<-file.path(out,"QueryRecheck",qu$raw[i])
  try(download.file(qu$URL[i],newfile,mode="wb"));Sys.sleep(1)
 }
 for(i in which(manifest$origin=="public")){
  newfile<-file.path(out,"QueryRecheck",manifest$file[i])
  try(download.file(manifest$member_or_URL[i],newfile,mode="wb"));Sys.sleep(1)
 }
 try(download.file("https://pmc-oa-opendata.s3.amazonaws.com/PMC6025801.1/13024_2018_266_MOESM1_ESM.xlsx",file.path(out,"QueryRecheck","TMT_original.xlsx"),mode="wb"))
 files<-list.files(file.path(out,"QueryRecheck"),full.names=TRUE)
 put(data.frame(name=basename(files),md5=unname(tools::md5sum(files))),"Refresh","QC")
}
P<-rd("Panel.csv");g<-P$gene;genes<-g[P$block!="Ref"];K<-length(genes)
stopifnot(!anyDuplicated(g),!anyDuplicated(P$human_id),!anyDuplicated(P$mouse_id),K==49)
L<-c("CTSB","CTSL","LAMP1","LAMP2");stopifnot(!any(L%in%genes))
# Biochemical main reactant to product only. Plus signs on NAD removed for portability.
edges<-read.table(text="from to genes kind
Trp NFK IDO1|IDO2|TDO2 oxidation
NFK Kyn AFMID hydrolysis
Kyn KYNA KYAT1|AADAT|KYAT3|GOT2 KAT
Kyn AA KYNU cleavage
Kyn 3HK KMO NADPH_dependent
3HK XA KYAT1|AADAT|KYAT3|GOT2 KAT_family
3HK 3HAA KYNU cleavage
3HAA ACMS HAAO oxidation
ACMS QA none spontaneous
ACMS AMS ACMSD diversion
AMS PIC none spontaneous
QA NaMN QPRT PRPP
NAc NaMN NAPRT PRPP
NaMN NAAD NMNAT1|NMNAT2|NMNAT3 adenylation
NAAD NAD NADSYN1 amidation
NAM NMN NAMPT PRPP
NR NMN NMRK1|NMRK2 phosphorylation
NMN NR NT5E extracellular_context
NMN NAD NMNAT1|NMNAT2|NMNAT3 adenylation
NAM MeNAM NNMT methylation
NAD NAM CD38|BST1|SARM1 NADase
NAD NAM PARP1|PARP2|PARP10 ADP_ribosylation
NAD NAM SIRT1|SIRT2|SIRT3|SIRT4|SIRT5|SIRT6|SIRT7 sirtuin
NAD NADH none redox_pool
NADH NAD none redox_pool
NAD NADP NADK|NADK2 phosphorylation
NADP NADPH NNT mitochondrial_forward
NADP NADPH G6PD|PGD PPP
NADP NADPH IDH1|IDH2 oxidative_direction
NADPH NADP TXNRD1|TXNRD2 thioredoxin
NADPH NADP GSR glutathione
NADPH NADP NQO1 quinone
GSH GSSG GPX4 indirect_defence
GSSG GSH GSR glutathione
superoxide peroxide SOD2 indirect_defence",header=TRUE,na.strings="")
eg<-strsplit(edges$genes,"|",fixed=TRUE)
stopifnot(setequal(setdiff(unique(unlist(eg)),"none"),genes))
edges$id<-sprintf("R%02d",seq_len(nrow(edges)))
edges$from<-as.character(edges$from);edges$to<-as.character(edges$to)
message("1 / 5  Check archived test families")
core<-rd("01_Core4.csv");other<-rd("04_Core4.csv")
stopifnot(isTRUE(all.equal(core$beta,other$beta)),identical(core$term,other$term),identical(core$q,other$q))
put(core,"01_Sun_core4");put(rd("R1_branch_membership.csv"),"02_Original_gates")
ex<-subset(rd("09_External_contrasts.csv"),definition=="Main"&model=="Primary")
put(ex,"03_External_original");pr<-rd("04_primary_BH24.csv");put(pr,"04_Original_BH24")
ss<-rd("08_panel_paired_sign_BH18.csv")
ss$retest_p<-mapply(function(a,b)binom.test(a,a+b)$p.value,ss$positive,ss$negative)
ss$retest_q<-p.adjust(ss$retest_p,"BH",n=18)
stopifnot(nrow(ss)==18,max(abs(ss$q_BH-ss$retest_q))<1e-10,all(ss$positive+ss$negative+ss$ties==ss$n))
ss$block<-P$block[match(ss$gene,g)]
ss$rank_abs_median_metabolic<-NA
take<-ss$gene%in%genes;ss$rank_abs_median_metabolic[take]<-rank(-abs(ss$median[take]))
put(ss,"05_Sun_MG2_MG0")
draw<-rd("26_equal_nuclei_draws.csv")
rob<-bind(lapply(split(draw,draw$gene),function(d)data.frame(gene=d$gene[1],B=nrow(d),p025=quantile(d$median,.025),median=median(d$median),p975=quantile(d$median,.975),positive=sum(d$median>0))))
put(rob,"06_Equal_nuclei");put(rd("25_oof_state_check.csv"),"07_OOF")
put(rd("28_posthoc_lysosome_components.csv"),"08_Sun_posthoc")
d1<-subset(rd("09_Panel50_HC3_and_QL.csv"),min_nuclei==20&group=="lateAD")
d2<-subset(rd("14_Panel50_LM_QL.csv"),group=="lateAD")
cols<-c("gene","n","beta","lo","hi","p","q100","QL_logFC","QL_q100")
put(rbind(data.frame(scope="Sun_all",d1[,cols]),data.frame(scope="Sun_paired_contrast",d2[,cols])),"09_Sun_lateAD")
kos<-rd("21_Kosoy_all.csv");put(subset(kos,gene%in%genes),"10_Kosoy_context")
# SOFT GSM parser. No imputation or fuzzy lookup of unmatched titles.
gsm<-function(k){
 r<-readLines(path(paste0(k,"_samples.txt")),warn=FALSE,encoding="UTF-8")
 z<-cumsum(startsWith(r,"^SAMPLE = "))
 bind(lapply(split(r[z>0],z[z>0]),function(x){
  getv<-function(tag){v<-x[startsWith(x,tag)][1];substring(v,nchar(tag)+1)}
  ch<-function(tag)getv(paste0("!Sample_characteristics_ch1 = ",tag,": "))
  title<-getv("!Sample_title = ")
  id<-switch(k,GSE352152=getv("!Sample_description = Library name: "),GSE269886=sub(",.*","",title),title)
  data.frame(id,GSM=getv("^SAMPLE = "),title,source=getv("!Sample_source_name_ch1 = "),age=ch("age"),sex=ch(if(k=="GSE99074")"gender" else "Sex"),genotype=ch("genotype"),batch=ch("batch"))
 }))
}
tab<-function(n)read.delim(path(n),check.names=FALSE,quote="",comment.char="")
pick<-function(m,ids,want){
 i<-match(want,ids);i[duplicated(ids)[i]%in%TRUE|duplicated(ids,fromLast=TRUE)[i]%in%TRUE]<-NA
 x<-m[i,,drop=FALSE];rownames(x)<-g;x
}
norm<-function(m,ids,mouse=FALSE){
 stopifnot(all(is.finite(m)),min(m)>=0,min(colSums(m))>0,!anyDuplicated(colnames(m)))
 y<-edgeR::calcNormFactors(edgeR::DGEList(counts=m,genes=data.frame(id=ids)),method="TMM")
 subm<-function(m)pick(m,sub("\\..*","",ids),if(mouse)P$mouse_id else P$human_id)
 list(x=subm(edgeR::cpm(y,log=TRUE,prior.count=2)),cp=subm(edgeR::cpm(y,log=FALSE)),depth=colSums(m),factor=y$samples$norm.factors)
}
# HC3 with residual t reference. Partial r uses residualization against Z only.
std<-function(x)as.numeric(scale(x))
fit<-function(x,y,Z){
 X<-cbind(Z,exposure=std(x));q<-qr(X);n<-nrow(X);k<-ncol(X)
 empty<-setNames(rep(NA_real_,7),c("b","se","lo","hi","p","r","maxh"))
 if(q$rank<k||n<=k+1)return(empty)
 H<-rowSums(qr.Q(q)^2)
 if(max(H)>.999999)return(empty)
 b<-unname(qr.coef(q,y)[k]);e<-qr.resid(q,y);w<-solve(crossprod(X),t(X))[k,]
 se<-sqrt(sum((e*w/(1-H))^2));ci<-qt(.975,n-k)*se
 qz<-qr(Z);r<-cor(qr.resid(qz,x),qr.resid(qz,y))
 c(b=b,se=se,lo=b-ci,hi=b+ci,p=2*pt(-abs(b/se),n-k),r=r,maxh=max(H))
}
# 2. Human donor series. TMM before extracting candidates. One mean per donor.
message("2 / 5  Human donor models")
hs<-c("GSE148822","GSE160936","GSE99074")
meta<-rd("Donor_region_metadata.csv");qc<-rd("Raw_matrix_QC.csv")
human<-function(k,depthQC=FALSE){
 if(k==hs[3]){
  da<-tab("GSE99074_HumanMicrogliaBrainCounts.txt.gz")
  a<-gsm(k);a$keep<-a$source=="microglia"&a$id%in%names(da)&!is.na(a$age)&!is.na(a$sex)
  if(!depthQC){put(a,k,"QC");put(data.frame(unmatched=setdiff(names(da)[-1],a$id)),"Human_unmatched","QC")}
  a<-a[a$keep,];stopifnot(nrow(a)==38,!anyDuplicated(a$id))
  if(depthQC){
   dd<-colSums(da[,a$id]);a<-a[dd>=.05*median(dd),]
  }
  m<-norm(as.matrix(da[,a$id]),da[[1]])
  D<-data.frame(donor=a$GSM,age=as.numeric(a$age),sex=a$sex,AD=0,depth=log2(m$depth),prefix=as.numeric(startsWith(a$id,"S")))
  x<-m$x;cp<-m$cp
  Z<-model.matrix(~age+sex,D);Z2<-model.matrix(~age+sex+depth+prefix,D)
  libs<-a$id
 }else{
  a<-subset(meta,accession==k&pathology_group!="CTR+")
  da<-rd(paste0(k,"_Main_raw_counts.csv.gz"))
  m<-norm(as.matrix(da[,a$GSM]),da$feature_id)
  q<-subset(qc,accession==k&definition=="Main")
  stopifnot(all(q$UMI[match(a$GSM,q$GSM)]==m$depth),all(table(a$donor_id)==2),!anyDuplicated(a[,c("donor_id","region_code")]))
  one<-!duplicated(a$donor_id);ids<-a$donor_id[one]
  for(v in c("age","sex","pathology_group"))stopifnot(all(a[[v]]==a[[v]][match(a$donor_id,a$donor_id)]))
  avg<-function(x)sapply(ids,function(id)rowMeans(x[,a$donor_id==id,drop=FALSE]))
  x<-avg(m$x);cp<-avg(m$cp)
  D<-data.frame(donor=ids,age=a$age[one],sex=a$sex[one],AD=as.numeric(a$pathology_group[one]=="AD"),depth=as.numeric(avg(rbind(log2(m$depth)))))
  Z<-model.matrix(~age+sex+AD,D);Z2<-model.matrix(~age+sex+AD+depth,D);libs<-a$GSM
 }
 if(depthQC)k<-paste0(k,"_depth")
 put(data.frame(id=libs,library=m$depth,TMM=m$factor),paste0(k,"_TMM"),"QC")
 stopifnot(nrow(Z)==ncol(x),qr(Z)$rank==ncol(Z))
 pass<-rowMeans(cp>=1)>=.5&apply(x,1,sd)>1e-8;pass[is.na(pass)]<-FALSE
 stopifnot(all(pass[L]))
 xx<-scale(t(x)); ly<-function(l)std(rowMeans(xx[,l,drop=FALSE]));y<-ly(L);y3<-ly(L[-1])
 put(data.frame(D,lysosome=y,t(x)),paste0(k,"_donors"),"QC")
 stats<-function(i){
  V<-x[i,];ok<-pass[i];u<-rep(NA_real_,ncol(x))
  if(ok)u<-sapply(seq_len(ncol(x)),function(j)fit(V[-j],y[-j],Z[-j,,drop=FALSE])["r"])
  res<-if(ok)fit(V,y,Z)else setNames(rep(NA_real_,7),c("b","se","lo","hi","p","r","maxh"))
  data.frame(study=k,gene=i,n=nrow(D),meanCPM=mean(cp[i,]),fraction=mean(cp[i,]>=1),eligible=ok,t(res),
   r3=if(ok)fit(V,y3,Z)["r"]else NA,rDepth=if(ok)fit(V,y,Z2)["r"]else NA,
   loo_min=if(ok)min(u)else NA,loo_max=if(ok)max(u)else NA)
 }
 res<-bind(lapply(genes,stats));res$q49<-p.adjust(res$p,"BH",n=K)
 # Cross-gene coexpression and branch scores have their own families. No inferred flux.
 mat<-xx[,genes];mat[,!pass[genes]]<-NA_real_
 blocks<-split(genes,P$block[seq_len(K)])
 br<-bind(lapply(names(blocks),function(b){
  all<-blocks[[b]];v<-all[pass[all]];ok<-length(v)>=max(2,ceiling(length(all)*.5))
  a<-if(ok)fit(rowMeans(mat[,v,drop=FALSE]),y,Z)else setNames(rep(NA_real_,7),c("b","se","lo","hi","p","r","maxh"))
  data.frame(study=k,block=b,pass=length(v),total=length(all),available=paste(v,collapse="|"),eligible=ok,t(a))
 }))
 br$q7<-p.adjust(br$p,"BH",n=7)
 cr<-matrix(NA_real_,K,K);jj<-pass[genes];cr[jj,jj]<-cor(qr.resid(qr(Z),mat[,jj]));ij<-which(upper.tri(cr),arr.ind=TRUE);vv<-cr[ij];df<-nrow(Z)-ncol(Z)-1
 p<-2*pt(-abs(vv)*sqrt(df/pmax(1-vv^2,1e-12)),df)
 net<-data.frame(study=k,A=genes[ij[,1]],B=genes[ij[,2]],r=vv,p,q=p.adjust(p,"BH",n=choose(K,2)))
  extra<-function(x,Z){
   r<-cor(qr.resid(qr(Z),x));diag(r)<-NA_real_;colMeans(abs(r),na.rm=TRUE)
 }
 list(res=res,br=br,net=net,pass=pass,mat=mat,Z=Z,Z2=Z2)
}
H<-setNames(lapply(hs,human),hs)
extract<-function(n)bind(lapply(H,"[[",n))
hh<-extract("res");hh$q147<-p.adjust(hh$p,"BH",n=3*K);put(hh,"11_Human_HC3")
bb<-extract("br");bb$q21<-p.adjust(bb$p,"BH",n=21);put(bb,"12_Branches")
net<-extract("net");net$q_all<-p.adjust(net$p,"BH",n=nrow(net));put(net,"13_Partial_edges")
wide<-function(col)matrix(hh[[col]],ncol=3,dimnames=list(genes,hs))
R<-wide("r");use<-complete.cases(R);med<-function(x)apply(x,1,median)
score<-function(m)rank(-med(m),na.last="keep",ties.method="min")
u<-R[use,,drop=FALSE]
ranks<-data.frame(gene=rownames(u),block=P$block[match(rownames(u),g)],u,positive=rowSums(u>0),median_r=med(u),rank=score(u),rank_abs=score(abs(u)),no_CTSB=score(wide("r3")[use,]),depth=score(wide("rDepth")[use,]))
for(j in 1:3)ranks[[paste0("omit_",hs[j])]]<-score(u[,-j])
ranks<-ranks[order(ranks$rank),];put(ranks,"14_Lysosome_ranking")
for(k in hs)P[[k]]<-H[[k]]$pass[g]
P$paired18<-g%in%ss$gene
P$common<-g%in%rownames(u)
for(k in hs)edges[[k]]<-sapply(eg,function(v)if(v[1]=="none")NA_integer_ else sum(H[[k]]$pass[v]))
put(edges,"15_Biochemical_graph")

put(rd("07_joint_components_BH18.csv"),"08b_Sun_joint")
# Additional prioritization views. No averaging across endpoints.
cen<-bind(lapply(hs,function(k)bind(lapply(rownames(u),function(v){
 j<-net$study==k & (net$A==v|net$B==v)&net$A%in%rownames(u)&net$B%in%rownames(u)
 data.frame(study=k,gene=v,n_edges=sum(j),mean_abs_r=mean(abs(net$r[j])),mean_signed_r=mean(net$r[j]),q_edges=sum(net$q_all[j]<.05))
}))))
put(cen,"16_Network_connectivity")
A<-matrix(cen$mean_abs_r,ncol=3,dimnames=list(rownames(u),hs))
center<-data.frame(gene=rownames(u),A,median_abs_mean=med(A),rank=score(A))
put(center[order(center$rank),],"17_Connectivity_rank")
humanAge<-bind(lapply(hs,function(k){
 m<-read.csv(file.path(out,"QC",paste0(k,"_donors.csv")),check.names=FALSE)
 Z<-if(k==hs[3])model.matrix(~sex,m)else model.matrix(~sex+AD,m)
 bind(lapply(genes,function(i){
 vals<-if(H[[k]]$pass[i])fit(m$age,m[[i]],Z)else setNames(rep(NA_real_,7),c("b","se","lo","hi","p","r","maxh"))
 data.frame(study=k,gene=i,n=nrow(m),ageSD=sd(m$age),t(vals),per10years=vals[1]*10/sd(m$age))
 }))
}))
humanAge$q147<-p.adjust(humanAge$p,"BH",n=3*K)
put(humanAge,"18_Human_age")
# Mouse RNA. Contrasts are group mean differences. No genotype-by-gate test.
message("3 / 5  Mouse library contrasts and protein data")
mouseIn<-function(k,file,unfiltered=FALSE){
 z<-tab(file);m<-gsm(k);stopifnot(!anyDuplicated(m$id),setequal(names(z)[-1],m$id))
 if(k=="GSE352152"){
  m$gate<-sub("^.*X([PNHLM])$","\\1",m$id);m$key<-sub("X[PNHLM]$","",m$id)
  m$keep<-m$genotype!="WT"&m$gate%in%c("P","N")&m$key%in%intersect(m$key[m$gate=="P"],m$key[m$gate=="N"])
  stopifnot(all(grepl("positive",m$title[m$keep&m$gate=="P"])),all(grepl("negative",m$title[m$keep&m$gate=="N"])))
 }else m$keep<-grepl("^(WT|APPPS1)_(4|6|12)m__",m$id)
 m$depth<-colSums(z[,m$id])
 m$design<-m$keep
 m$depth_ok<-m$depth>=.05*median(m$depth[m$keep])
 if(!unfiltered)m$keep<-m$keep&m$depth_ok
 if(unfiltered)k<-paste0(k,"_all_depth")
 a<-m[m$keep,];n<-norm(as.matrix(z[,a$id]),z[[1]],TRUE)
 m$TMM<-NA_real_;m$TMM[m$keep]<-n$factor
 put(m,k,"QC");put(data.frame(gene=g,n$x),paste0(k,"_logCPM"),"QC")
 list(x=n$x,cp=n$cp,d=a)
}
mo<-mouseIn("GSE352152","GSE352152_raw_counts_X04_gated_microglia.txt.gz")
app<-mouseIn("GSE269886","GSE269886_raw_count_matrix.txt.gz")
pre<-function(k){
 d<-rd(paste0(k,"_model.csv.gz"));i<-match(P$mouse,d$symbol)
 i[P$mouse%in%d$symbol[duplicated(d$symbol)]]<-NA
 data.frame(gene=g,series=k,contrast="P_minus_N",d[i,c("estimate","se","lo","hi","p","q_genome")])
}
old<-rbind(pre("GSE165306"),pre("GSE229418"))
put(old,"19_Archived_XO4")
d<-mo$d;ip<-which(d$gate=="P");im<-match(d$key[ip],d$key[d$gate=="N"]);in0<-which(d$gate=="N")[im]
stopifnot(all(d$key[ip]%in%d$key[in0]),length(ip)==10,all(table(d$key,d$gate)==1),all(d$batch[ip]==d$batch[in0]),all(d$genotype[ip]==d$genotype[in0]))
dif<-mo$x[,ip]-mo$x[,in0];colnames(dif)<-d$key[ip]
put(data.frame(gene=g,dif),"20_XO4_prefix_deltas")
pair<-bind(lapply(unique(d$genotype),function(type){
 j<-d$genotype[ip]==type;z<-dif[,j];a<-rowMeans(z);b<-apply(z,1,sd)/sqrt(ncol(z));w<-qt(.975,ncol(z)-1)*b
 data.frame(gene=g,genotype=type,n=ncol(z),estimate=a,lo_prefix=a-w,hi_prefix=a+w,positive=rowSums(z>0),CPM1=rowMeans(mo$cp[,d$genotype==type]>=1))
}))
put(pair,"21_XO4_groups")
C<-function(x,a,b,task) data.frame(gene=g,contrast=task,n1=sum(a),n0=sum(b),mean1=rowMeans(x[,a,drop=FALSE]),mean0=rowMeans(x[,b,drop=FALSE]),estimate=rowMeans(x[,a,drop=FALSE])-rowMeans(x[,b,drop=FALSE]))
by_age<-function(app)bind(lapply(c("4m","6m","12m"),function(age){
 a<-app$d$age==age;gen<-app$d$genotype
 C(app$x,a&gen=="APPPS1",a&gen=="WT",paste0("APPPS1_",age))
}))
ag<-by_age(app)
put(ag,"22_APPPS1_CD11b")
rawag<-by_age(mouseIn("GSE269886","GSE269886_raw_count_matrix.txt.gz",TRUE))
put(rawag,"22b_APPPS1_all_depth")
lib<-rd("01_Library_crosswalk.csv");tp<-tab("GSE205803_matrix_raw.tpm.txt.gz")
stopifnot(setequal(lib$library,names(tp)[-1]),all(table(lib$months,lib$fraction)==4))
tx<-pick(log2(as.matrix(tp[,lib$library])+1),tp$Feature,P$mouse)
ab<-bind(lapply(c(2,18),function(a)C(tx,lib$months==a&lib$fraction=="Positive",lib$months==a&lib$fraction=="Negative",paste0("Ab42_",a,"m"))))
put(ab,"23_Ab42_sorted")
prot<-rd("TMT.csv");px<-pick(as.matrix(prot[,3:11]),prot$symbol,P$mouse)
flag<-pick(as.matrix(prot[,12:20]),prot$symbol,P$mouse)
PT<-bind(lapply(c("F","L"),function(v){
 a<-startsWith(colnames(px),v);b<-startsWith(colnames(px),"W")
 x<-C(px,a,b,if(v=="F")"5xFAD_WT" else "LPS_WT")
 x$imputed<-rowSums(flag[,a|b]);x$unimputed<-ifelse(x$imputed==0,x$estimate,NA)
 x$se<-sqrt(apply(px[,a],1,var)/3+apply(px[,b],1,var)/3)
 x$p<-apply(px,1,function(z)if(all(is.finite(z[a|b])))t.test(z[a],z[b])$p.value else NA_real_)
 x$p[x$imputed>0|!x$gene%in%genes]<-NA_real_;x
}))
PT$q98<-p.adjust(PT$p,"BH",n=2*K)
put(PT,"24_TMT_protein")
# Age LC-MS, portal RNA and overlap checks
message("4 / 5  Metabolic network and age")
a<-readRDS(path("Public_arrays.rds"));z<-a$agg;ages<-as.numeric(sub(" .*","",z$group))
stopifnot(identical(ages,rep(c(1,12,18,30),c(8,6,9,6))),all(z$x>0))
id<-rd("02_Identity.csv")
idx<-c(id$age_row,716,717,7295,7636,7443,3262)
labs<-c(id$feature,"NADP","NAM-oxide","PIC","Formyl-Kyn","NaR","5-HTP")
idt<-data.frame(feature=labs,portal=z$id[idx,],family=rep(c("locked","added"),c(8,6)))
stopifnot(all(na.omit(as.character(idt$portal.label[1:8])==id$source_label)))
put(idt,"25_Peak_dictionary")
xx<-log2(z$x[idx,]);rownames(xx)<-labs
put(data.frame(feature=labs,xx),"26_Log2_peak_area")
ageP<-function(x,time){
 apply(x,1,function(v)if(all(is.finite(v))&&sd(v)>0)oneway.test(v~factor(time))$p.value else NA_real_)
}
ageTable<-function(x,keep,family){
 time<-ages[keep];x<-x[,keep,drop=FALSE]
 p<-ageP(x,time);adj<-function(p)p.adjust(p,"BH",n=nrow(x))
 m<-sapply(sort(unique(time)),function(j)rowMeans(x[,time==j,drop=FALSE]))
 colnames(m)<-paste0("month",sort(unique(time)))
 lo<-sapply(seq_along(time),function(j)adj(ageP(x[,-j,drop=FALSE],time[-j])))
 data.frame(family=family,feature=rownames(x),m,p=p,q=adj(p),omissions_pass=rowSums(lo<.05),omissions=length(time),worst_q=apply(lo,1,max))
}
adult<-ages>=12;allm<-ages>0
aa<-ageTable(xx[1:8,],allm,"BH8");ad<-ageTable(xx[1:8,],adult,"BH8_adult")
ref<-rd("06_Age_omnibus.csv")
stopifnot(isTRUE(all.equal(aa$q,ref$BH_8,tol=1e-8,check.attributes=FALSE)))
put(aa,"27_Locked_age");put(ad,"28_Adult_age")
all14<-ageTable(xx,allm,"BH14");ad14<-ageTable(xx,adult,"BH14_adult")
put(all14,"29_Expanded_age");put(ad14,"30_Expanded_adult")
top<-c("Kyn","Kyn","QA","NMN","NAD","NAD");bot<-c("Trp-A","Trp-B","Kyn","NAM","NMN","QA")
rr<-xx[top,]-xx[bot,];rownames(rr)<-paste(top,bot,sep="/")
rt<-ageTable(rr,allm,"BH6");rt2<-ageTable(rr,adult,"BH6_adult")
put(rt,"31_Logratios");put(rt2,"32_Logratios_adult")
back<-log2(z$x[-na.omit(idx),])
adj<-sweep(xx,2,apply(back,2,median))
put(ageTable(adj,allm,"BH14_recentered"),"33_Centered_age")
cc<-cor(xx["NAD",],xx["QA",])
corr<-as.numeric(cor(t(back),xx["NAD",]))
put(data.frame(r_NAD_QA=cc,sd_logratio=sd(rr["NAD/QA",]),others=nrow(back),as_high=sum(corr>=cc),r_adult=cor(xx["NAD",adult],xx["QA",adult])),"34_Peak_similarity")
f<-a$fad
fi<-match(idt$portal.label,f$id$label);fi[is.na(idt$portal.label)]<-NA
fx<-log2(f$x[fi,]);cv<-f$group=="Ctrl"
put(data.frame(feature=labs,matched=fi,Ctrl=rowMeans(fx[,cv]),FAD=rowMeans(fx[,!cv]),difference=rowMeans(fx[,!cv])-rowMeans(fx[,cv]),n_identical_12m=rowSums(fx[,cv]==xx[,ages==12])),"35_FAD_partial")
portal<-function(z)pick(log2(z$x+1),z$id$label,P$mouse)
ra<-portal(a$rna);rf<-portal(a$rfd)
RNA<-rbind(bind(lapply(c(12,18,30),function(k)C(ra,a$rna$group==paste(k,"month"),a$rna$group=="1 month",paste0("age",k,"_1")))),C(rf,a$rfd$group=="5FAD",a$rfd$group=="WT","5FAD_WT"))
put(RNA,"36_Portal_RNA")
put(data.frame(gene=g,at01=rowSums(abs(ra-log2(1.1))<1e-9),ra,rf),"37_Portal_logTPM")
# Evidence matrix. Never combine tests from the same donors as independent votes.
get<-function(x,n="estimate")x[[n]][match(g,x$gene)]
D<-data.frame(P,Sun_state=get(ss,"median"),Sun_q18=get(ss,"retest_q"),Sun_late=get(d1,"beta"),Sun_q100=get(d1,"q100"),Lys_rank=get(ranks,"rank"),Connectivity_rank=get(center,"rank"),
XO4_165306=get(subset(old,series=="GSE165306")),XO4_229418=get(subset(old,series=="GSE229418")),XO4_App=get(subset(pair,genotype=="AppNL-G-F")),XO4_KO=get(subset(pair,genotype!="AppNL-G-F")),Ab_2=get(subset(ab,contrast=="Ab42_2m")),Ab_18=get(subset(ab,contrast=="Ab42_18m")),TMT_FAD=get(subset(PT,contrast=="5xFAD_WT"),"unimputed"),RNA_FAD=get(subset(RNA,contrast=="5FAD_WT")))
put(D,"38_Evidence_matrix")
put(subset(D,gene=="NAMPT"),"39_NAMPT")
stopifnot(nrow(ex)==12,nrow(pr)==24,sum(P$paired18&P$block!="Ref")==8,sum(!is.na(core$q))==2)
print(subset(D,gene=="NAMPT"));print(subset(pair,gene=="NAMPT"))
message("5 / 5  Figures and checks")
put(rd("02_module_gate.csv"),"02b_Sun_module_gate")
put(rd("01_gene_eligibility.csv"),"02c_Sun_gene_gate")
# Sensitivity to library depth and leave-one-study-out ranking
altH<-human("GSE99074",TRUE);put(altH$res,"40_Human_depth_check")
alt<-function(h,design="Z",drop=NULL){
 v<-h$mat[,rownames(u),drop=FALSE];z<-h[[design]]
 if(length(drop)){v<-v[-drop,,drop=FALSE];z<-z[-drop,,drop=FALSE]}
 r<-cor(qr.resid(qr(z),v));diag(r)<-NA_real_;colMeans(abs(r),na.rm=TRUE)
}
A2<-sapply(H,alt,design="Z2")
ccr<-data.frame(gene=rownames(u),rank=score(A),adjust_depth=score(A2),exclude_shallow=score(cbind(A[,1:2],alt(altH))))
for(j in 1:3)ccr[[paste0("omit_",hs[j])]]<-score(A[,-j])
loo<-bind(lapply(1:3,function(j)bind(lapply(seq_len(nrow(H[[j]]$mat)),function(i){
 B<-A;B[,j]<-alt(H[[j]],drop=i)
 data.frame(omit_study=hs[j],index=i,gene=rownames(u),rank=score(B))
}))))
ccr$min_loo<-sapply(ccr$gene,function(i)min(loo$rank[loo$gene==i]))
ccr$max_loo<-sapply(ccr$gene,function(i)max(loo$rank[loo$gene==i]))
put(ccr,"41_Connectivity_stability");put(loo,"42_Connectivity_deletions")
# Harmonized common genes for the network regardless of within-cohort branch availability.
harm<-bind(lapply(names(H),function(k){
 h<-H[[k]];m<-read.csv(file.path(out,"QC",paste0(k,"_donors.csv")))
 bind(lapply(unique(P$block[1:K]),function(b){
 v<-P$gene[P$common&P$block==b]
 res<-if(length(v)>=2)fit(rowMeans(h$mat[,v,drop=FALSE]),m$lysosome,h$Z)else setNames(rep(NA_real_,7),c("b","se","lo","hi","p","r","maxh"))
 data.frame(study=k,block=b,genes=paste(v,collapse="|"),N=length(v),t(res))
 }))
}))
harm$q21<-p.adjust(harm$p,"BH",n=21);put(harm,"43_Common_subset")
targets<-c("AFMID","KYNU","HAAO","QPRT","NADSYN1","NMNAT1","NMNAT3","NMRK1","BST1","SIRT6","TXNRD1","GPX4")
SA<-bind(lapply(hs,function(k){
 h<-H[[k]]
 bind(lapply(targets,function(v){
 z<-h$mat[,v];nm<-h$mat[,"NAMPT"];ch<-function(i)cor(qr.resid(qr(h$Z[-i,]),z[-i]),qr.resid(qr(h$Z[-i,]),nm[-i]))
 d<-sapply(seq_along(z),ch);s<-subset(net,study==k&((A=="NAMPT"&B==v)|(B=="NAMPT"&A==v)))
 data.frame(study=k,gene=v,r=s$r,q_all=s$q_all,r_depth=cor(qr.resid(qr(h$Z2),nm),qr.resid(qr(h$Z2),z)),min_r=min(d),max_r=max(d))
 }))
}))
put(SA,"44_NAMPT_partners")
# All pathway-level test families retain the planned denominator, including missing slots.
allq<-data.frame(family=c("Human gene to lysosome","Human age","Human gene pairs","Branches","Common subset","Age","Adult","Expanded age","Expanded adult","Ratios","Adult ratios","Mouse protein"),slots=c(147,147,nrow(net),21,21,8,8,14,14,6,6,98))
qs<-list(hh$q147,humanAge$q147,net$q_all,bb$q21,harm$q21,aa$q,ad$q,all14$q,ad14$q,rt$q,rt2$q,PT$q98[PT$gene%in%genes])
allq$estimated<-sapply(qs,function(v)sum(is.finite(v)))
allq$BH05<-sapply(qs,function(v)sum(v<.05,na.rm=TRUE))

# Replicability screen. Two signs tested, Bonferroni partial conjunction (at least two
# of three cohorts). Multiplicity over every unordered pair common to all series.
sel<-subset(net,A%in%rownames(u)&B%in%rownames(u))
spl<-split(sel,paste(sel$A,sel$B,sep="~"))
repl<-bind(lapply(spl,function(z){
 stopifnot(identical(z$study,hs))
 ppos<-ifelse(z$r>=0,z$p/2,1-z$p/2)
 pneg<-ifelse(z$r<=0,z$p/2,1-z$p/2)
 data.frame(A=z$A[1],B=z$B[1],R148822=z$r[1],R160936=z$r[2],R99074=z$r[3],median_r=median(z$r),same_sign=length(unique(sign(z$r)))==1,
 p_2of3=min(1,4*min(sort(ppos)[2],sort(pneg)[2])))
}))
stopifnot(nrow(repl)==choose(nrow(u),2))
repl$q_2of3<-p.adjust(repl$p_2of3,"BH")
put(repl[order(repl$q_2of3,repl$p_2of3),],"46_Cross_study_edges")
# Network sensitivity without turnover/redox support. No selection on empirical effects.
small<-P$gene[P$common&P$block%in%paste0("B",1:5)]
A3<-sapply(H,function(h){
 r<-cor(qr.resid(qr(h$Z),h$mat[,small]))
 diag(r)<-NA_real_;colMeans(abs(r),na.rm=TRUE)
})
sm<-data.frame(gene=small,A3,median_r_abs=med(A3),rank=score(A3))
put(sm[order(sm$rank),],"47_Synthesis_subnetwork")
# Machine-readable directed reaction table with measured and unmeasured nodes.
connect<-c(Trp="Trp-A|Trp-B",NFK="Formyl-Kyn",Kyn="Kyn",QA="QA",PIC="PIC",NMN="NMN",NAM="NAM",NAD="NAD",NADP="NADP")
ids<-unique(c(edges$from,edges$to))
nd<-data.frame(node=ids,feature_annotation=unname(connect[ids]))
nd$named_peak<-!is.na(nd$feature_annotation)
put(nd,"48_Metabolite_nodes")
em<-bind(lapply(seq_along(eg),function(j)data.frame(reaction=edges$id[j],from=edges$from[j],to=edges$to[j],gene=eg[[j]],block=P$block[match(eg[[j]],g)],common=P$common[match(eg[[j]],g)])))
put(em,"49_Reaction_members")
# QC checks: reference sequence, eligibility and rank concordance.
stopifnot(all(abs(sapply(H,alt)-A)<1e-8),all(D$gene==P$gene),all(unlist(lapply(H,function(h)all(is.finite(h$mat[,rownames(u)]))))),nrow(app$d)==23,nrow(mo$d)==20)
writeLines(c("PASS","Input digests checked. Original Sun core and signs checked. Original age BH8 reproduced.","Only supplied aggregate results enter Sun/Kosoy. No individual Sun data read."),file.path(out,"QC","PASS.txt"))
# Secondary direct test of the archived contrasts in a common-gene assay.
# D34* and D14* reproduce signs and constituent genes, not the Sun scaling reference.
cmp<-bind(lapply(hs,function(k){
 h<-H[[k]];x<-h$mat
 ly<-read.csv(file.path(out,"QC",paste0(k,"_donors.csv")))$lysosome
 z<-list(M1=x[,"NAMPT"],M3=std(rowMeans(x[,c("KYNU","HAAO")])),M4=x[,"QPRT"])
 models<-list(D14_star=z$M1-z$M4,D34_star=z$M3-z$M4,NAMPT_joint=z$M1,QPRT_joint=z$M4)
 bind(lapply(names(models),function(i){
  Z<-switch(i,NAMPT_joint=cbind(h$Z,M3=z$M3,M4=z$M4),QPRT_joint=cbind(h$Z,M3=z$M3,M1=z$M1),h$Z)
  v<-models[[i]]
  ef<-fit(v,ly,Z);df<-length(v)-ncol(Z)-1
  classical<-2*pt(-abs(ef["r"])*sqrt(df/(1-ef["r"]^2)),df)
  delete<-sapply(seq_along(v),function(j)fit(v[-j],ly[-j],Z[-j,,drop=FALSE])["r"])
  data.frame(study=k,model=i,n=length(v),t(ef),classical_p=classical,loo_min=min(delete),loo_max=max(delete))
 }))
}))
cmp$q12<-p.adjust(cmp$p,"BH",n=12)
cmp$classical_q12<-p.adjust(cmp$classical_p,"BH",n=12)
put(cmp,"50_Contrast_lysosome")
allq<-rbind(allq,data.frame(family=c("2 of 3 same sign","External balance and joint"),slots=c(nrow(repl),12),estimated=c(nrow(repl),sum(is.finite(cmp$p))),BH05=c(sum(repl$q_2of3<.05),sum(cmp$q12<.05,na.rm=TRUE))))
put(allq,"45_Families")


# Vector PDF and high-resolution PNG. Plot coordinates are in a 120 x 81 grid.
ink<-"#15324A";mut<-"#466176";sea<-"#007D78";bl<-"#326EAA";rust<-"#BE4B35";och<-"#A96A16"
lt<-"#F0F5F8";line<-"#CAD7E0"
lab<-function(x,y,s,sz=1,c=ink,b=1,a=.5,...)text(x,y,s,cex=sz,col=c,font=b,adj=c(a,.5),...)
left<-function(...)lab(...,a=0)
seg<-function(x,y,xx,yy,c=line,w=1,...)segments(x,y,xx,yy,col=c,lwd=w,...)
headp<-function(x,y,l,s){left(x,y,l,1.32,sea,2);left(x+3.6,y,s,1.15,ink,2)}
fld<-function(x,y,xx,yy,c=lt)rect(x,y,xx,yy,col=c,border=NA)
fill<-colorRampPalette(c("#22588F","#9CC7DD","#F6F8F8","#F1B08B","#A73427"))(201)
tile<-function(x,y,w,h,v,str,lim=1,sz=.95){
 val<-max(-1,min(1,v/lim))
 co<-if(is.finite(v))fill[101+round(100*val)]else "#E5EAEE"
 fld(x-w/2,y-h/2,x+w/2,y+h/2,co);lab(x,y,if(is.finite(v))str else "-",sz,if(is.finite(v)&&abs(val)>.65)"white"else ink,2)
}
makefig<-function(name,draw){
 for(type in c("pdf","png")){
 f<-file.path(out,"Figures",paste0(name,".",type))
 if(type=="pdf")pdf(f,12,8.1,pointsize=12,useDingbats=FALSE)else png(f,width=3600,height=2430,res=300,pointsize=12)
 tryCatch({
 par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",fg=ink)
 plot.new();plot.window(c(0,120),c(0,81));draw()
 },finally=dev.off())
 }
}
blocks<-c("Trp entry","KAT branch","3-HK / QA","NaMN to NAD+","NAM / NR","NAD+ use","Redox support")
makefig("A_Pathways",function(){
 headp(1,78,"A","Tryptophan catabolism and de novo NAD+ synthesis")
 node<-function(x,y,s,yes=FALSE,w=10){
  rect(x-w/2,y-2.15,x+w/2,y+2.15,col=if(yes)sea else "white",border=if(yes)sea else "#7390A6",lwd=1.4)
  lab(x,y,s,1.02,if(yes)"white"else ink,2)
 }
 ar<-function(x,y,u,v,c=mut)arrows(x,y,u,v,length=.085,angle=25,col=c,lwd=1.7)
 track<-function(y,x,names,obs,enz){
 for(i in seq_along(x)){
  node(x[i],y,names[i],obs[i])
  if(i>1){
   ar(x[i-1]+5.2,y,x[i]-5.25,y)
   lab(mean(x[c(i-1,i)]),y+3.65,enz[i-1],.89,mut,2)
  }
 }}
 track(69,c(7,28,49,70,91,112),c("Trp","NFK","Kyn","3-HK","3-HAA","ACMS"),c(T,T,T,F,F,F),c("IDO1/2, TDO2","AFMID","KMO","KYNU","HAAO"))
 for(i in 1:3){
 x<-c(49,70,91)[i];xx<-c(42,58,93)[i];if(i==3)x<-112
 ar(x,66.7,xx,60.4);node(xx,58,c("KYNA","XA","AMS")[i])
 lab((x+xx)/2-if(i==3)5.3 else 4,if(i==3)64.8 else 63.6,c("KAT","KAT","ACMSD")[i],.88,mut,2)}
 ar(87.8,58,80,58);node(75,58,"PIC",TRUE,w=9)
 ar(112,66.8,112,49.4)
 left(1.5,61,"Filled nodes",1,sea,2);left(1.5,57.8,"Named age LC-MS feature",.98,mut)
 left(1.5,54.7,"Open nodes lack a selected peak",.93,mut)
 lab(106,55,"spont.",.85,mut)
 x<-c(112,91,70,49);for(i in 1:4){
 node(x[i],47,c("QA","NaMN","NAAD","NAD+")[i],i%in%c(1,4))
 if(i>1){ar(x[i-1]-5.2,47,x[i]+5.2,47);lab(x[i]+10.5,50.7,c("QPRT","NMNAT","NADSYN1")[i-1],.86,mut,2)}}
 node(91,37,"NA");ar(91,39.25,91,44.7);lab(96.6,42,"NAPRT",.85,mut,2)
 node(28,47,"NMN",TRUE);node(7,47,"NAM",TRUE);node(28,37,"NR")
 ar(12.3,47,22.8,47,rust);lab(17.5,50.6,"NAMPT",1,rust,2)
 ar(33.2,47,43.8,47);lab(38.5,50.6,"NMNAT",.89,mut,2)
 ar(28,39.3,28,44.65);lab(21.8,42,"NMRK",.87,mut,2)
 node(70,37,"NADP+",TRUE);ar(54.2,44.9,64.8,38);lab(62,44,"NADK",.84,mut,2)
 seg(49,44.8,49,32,mut,1.6);seg(49,32,7,32,mut,1.6);ar(7,32,7,44.7)
 lab(28,29.8,"NADases, PARPs and sirtuins",.93,mut,2)
 left(55,30,"Arrows show selected reactions. No flux was measured.",.98,mut)
 seg(1,27.5,119,27.5)
 headp(1,24.6,"B","Genes passing the expression gate in all three human series")
 for(j in 1:7){
  x<-9+(j-1)*17
  v<-P$common[P$block==paste0("B",j)];m<-length(v)
  lab(x,20.3,blocks[j],.91,ink,2)
  fld(x-6,11,x+6,15.5);fld(x-6,11,x-6+12*mean(v),15.5,if(j==5)rust else sea)
  lab(x,7.8,paste0(sum(v)," / ",m),1.18,ink,2)
 }
 left(1,2.8,"Reference reactions are simplified. All 35 links and individual enzyme assignments are listed in Tables 15 and 49.",.98,mut)
})
makefig("B_Human_priority",function(){
 headp(1,78,"A","Within-donor state contrast")
 headp(60,78,"B","Connectivity rank across 34 genes")
 s<-ss[take,];s<-s[order(-s$median),]
 for(j in seq_len(nrow(s))){
 y<-71-3.52*(j-1);co<-if(s$gene[j]=="NAMPT")rust else sea
 left(1,y,s$gene[j],1,co,2)
 seg(14,y,45,y,"#DFE9EE")
 x<-14+31*s$positive[j]/(s$positive[j]+s$negative[j])
 seg(29.5,y,x,y,co,2.5);points(x,y,pch=16,col=co,cex=1.2)
 lab(51,y,sprintf("%+.3f",s$median[j]),1,co,2)
 }
 seg(29.5,44.5,29.5,73,mut,1,lty=2)
 lab(c(14,29.5,45),43.5,c("0","50","100%"),.88,mut)
 lab(51,74.5,"Median",.94,mut,2)
 left(1,40.5,"MG2 > MG0 among non-ties   |   113 donors",.98,mut)
 k<-ccr[match(c("SIRT6","BST1","NMNAT1","HAAO","NAMPT","QPRT","KYNU","GPX4"),ccr$gene),]
 for(j in seq_len(nrow(k))){
 y<-71-3.52*(j-1);co<-if(k$gene[j]=="NAMPT")rust else bl
 left(60,y,k$gene[j],1,co,2)
 rx<-function(x)74+36*(x-1)/33
 seg(rx(1),y,rx(34),y,"#E1E9ED");seg(rx(k$min_loo[j]),y,rx(k$max_loo[j]),y,co,2.4)
 points(rx(k$rank[j]),y,pch=16,col=co,cex=1.18);lab(115,y,k$rank[j],1,co,2)
 }
 lab(rx(c(1,10,20,30,34)),43.5,c(1,10,20,30,34),.9,mut)
 left(60,40.5,"Lines span all 65 leave-one-donor-out ranks",.98,mut)
 seg(1,38.2,119,38.2)
 headp(1,35.2,"C","NAMPT partners")
 headp(61,35.2,"D","Lysosome coexpression")
 for(k in 1:2){
 v<-if(k==1)c("KYNU","HAAO","QPRT","NADSYN1","NMNAT3","BST1")else c("GPX4","PARP1","AFMID","QPRT","KYNU","NAMPT")
 x<-c(22,35.5,49)+60*(k-1);lab(x,30.7,c("148822","160936","99074"),.96,mut,2)
 for(i in seq_along(v)){
  y<-26.9-(i-1)*3.98;left(1+60*(k-1),y,v[i],1,if(v[i]=="NAMPT")rust else ink,2)
  vs<-if(k==1)SA$r[SA$gene==v[i]]else R[v[i],]
  for(j in 1:3)tile(x[j],y,13.1,3.7,vs[j],sprintf("%+.2f",vs[j]))
 }
 }
 left(1,2.3,"Cells show adjusted partial correlations by GEO series. Blue is negative, red is positive. Ranks are descriptive.",.97,mut)
})
makefig("C_Age_metabolites",function(){
 plotage<-function(name,x,y,k){
  col<-c(bl,sea,och,rust)
  headp(x,y,LETTERS[k],name)
  val<-xx[name,];val<-val-mean(val[ages==1]);rg<-range(val);z0<-function(v)y-22+(v-rg[1])/diff(rg)*14.5
  for(i in pretty(rg,n=3)){if(i<rg[1]-.1*diff(rg)||i>rg[2]+.1*diff(rg))next
   seg(x+6,z0(i),x+34,z0(i),"#E3EAEF")
   lab(x+2.5,z0(i),round(i,2),.8,mut)}
  for(i in 1:4){
   v<-val[ages==c(1,12,18,30)[i]];u<-x+9+7*(i-1)
   points(u+seq(-1.75,1.75,length.out=length(v)),z0(v),pch=16,cex=.85,col=col[i])
   seg(u-2.3,z0(mean(v)),u+2.3,z0(mean(v)),ink,2.2)
   lab(u,y-25,c(1,12,18,30)[i],.88,mut)
  }
  left(x,y-29,sprintf("q8   %.4f   /   %.4f adult",aa$q[aa$feature==name],ad$q[ad$feature==name]),.96,ink,2)
 }
 for(i in 1:6)plotage(c("Trp-A","Kyn","QA","NAM","NMN","NAD")[i],c(1,41,81)[(i-1)%%3+1],if(i<=3)77.7 else 42,i)
 seg(1,9,119,9)
 left(1,6,"Age in months (8, 6, 9 and 6 mice). Each point is a log2 peak area centered on the 1-month group mean.",1,ink)
 left(1,2.7,"Bars mark group means. Welch tests use all four ages or only ages 12-30 months. Panels use separate scales.",.99,mut)
})
makefig("D_Mouse_contexts",function(){
 headp(1,78,"A","NAMPT in XO4-sorted libraries")
 headp(61,78,"B","APP/PS1 RNA and depth sensitivity")
 map<-function(v)8+43*(v+2.4)/4.8
 for(j in 1:2){
  v<-dif["NAMPT",d$genotype[ip]==unique(d$genotype)[j]]
  y<-c(67,54)[j];left(1,y+5,if(j==1)"App knock-in"else "App knock-in with Trem2 loss",1,ink,2)
  seg(8,y,51,y);points(map(v),rep(y,length(v))+seq(-1.6,1.6,length.out=length(v)),pch=16,cex=1.15,col=sea)
  points(map(mean(v)),y,pch=18,cex=1.9,col=rust)
 }
 seg(map(0),50,map(0),70,mut,1,lty=2)
 lab(map(c(-2,-1,0,1,2)),47.6,-2:2,.9,mut);left(1,44,"XO4+ minus XO4- log2 CPM. Diamonds are means.",.96,mut)
 m<-subset(ag,gene=="NAMPT")$estimate;raw<-subset(rawag,gene=="NAMPT")$estimate
 map2<-function(x)75+39*(x+2.5)/3.5
 for(j in 1:3){
  y<-70-8.5*(j-1);left(61,y,paste0(c(4,6,12)[j]," mo"),1,ink,2);seg(75,y,114,y)
  seg(map2(raw[j]),y,map2(m[j]),y,mut,1.6)
  points(map2(raw[j]),y,pch=1,cex=1.5,col=rust,lwd=1.5)
  points(map2(m[j]),y,pch=16,cex=1,col=bl)
 }
 seg(map2(0),50,map2(0),73,mut,1,lty=2);lab(map2(-2:1),47.6,-2:1,.9,mut)
 left(61,44,"APP/PS1 minus WT log2 CPM. Open = all depths.",.98,mut)
 seg(1,41,119,41)
 headp(1,37.8,"C","RNA and protein contrasts across separate mouse experiments")
 lab(seq(26,110,length.out=7),33.2,c("XO4 A","XO4 B","XO4 C","Ab 2m","Ab 18m","FAD RNA","FAD TMT"),.91,mut,2)
 v<-c("HAAO","QPRT","NAMPT","TXNRD1","GPX4")
 m<-as.matrix(D[match(v,g),c("XO4_165306","XO4_229418","XO4_App","Ab_2","Ab_18","RNA_FAD","TMT_FAD")])
 for(i in 1:5){
  y<-28.7-(i-1)*4.5;left(1,y,v[i],1,if(i==3)rust else ink,2)
  for(j in 1:7)tile(seq(26,110,length.out=7)[j],y,13.5,4.15,m[i,j],sprintf("%+.2f",m[i,j]),1.5)
 }
 left(1,5.5,"XO4 A-C are GSE165306, GSE229418 and the App arm of GSE352152. Ab denotes sorted Abeta42 libraries.",.95,mut)
 left(1,2.3,"Values use study-specific log scales. Color clips at +/-1.5. Dashes denote unavailable data. No pooled effect.",.95,mut)
})

writeLines(capture.output(sessionInfo()),file.path(out,"QC","sessionInfo.txt"))
message("Completed ",out)
invisible(out)
}
Stage4_1_output <- run41()
