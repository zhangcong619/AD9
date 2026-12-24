# AD9 | Upstream analysis source. Original figure numbers are local to this step.
# AD9 Stage 2.2  v1.0.0   2026-12-20   Public processed data, exploratory only
# source("E:/AD9/Stage2_2_AD9.R",encoding="UTF-8")
# 完整包解压至 E:/AD9/ （保留 AD9_Stage2_2_Source 子目录）可全程离线。
# 仅有脚本时自动联网下载。缺文件时优先检查 Stage 2.1 原始缓存，严格校验 MD5。
local({
run22 <- function(){
 op<-options(stringsAsFactors=FALSE,timeout=max(getOption("timeout"),600),digits=14,OutDec=".",contrasts=c("contr.treatment","contr.poly"))
 on.exit(options(op))
 ck<-function(b,s="Stage 2.2 核验失败") if(!isTRUE(b))stop(s,call.=FALSE)
 ck(getRversion()>="4.2","需要 R >=4.2")
 for(j in c("Matrix","limma","edgeR","statmod")) ck(requireNamespace(j,quietly=TRUE),paste("缺少已安装的包",j))
 root<-Sys.getenv("AD9_ROOT","E:/AD9");ck(dir.exists(root),paste("请检查项目根目录",root))
 root<-normalizePath(root,winslash="/");fp<-file.path
 home<-fp(root,"21_Stage2_2_Amyloid_Function_v1.0")
 cache<-fp(home,"cache")
 out<-fp(home,paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
 if(dir.exists(out))out<-tempfile("Run_",home)
 td<-fp(out,"Tables");fig<-fp(out,"Figures");ge<-fp(out,"Genome")
 for(v in c(cache,td,fig,ge))if(!dir.exists(v))ck(dir.create(v,recursive=TRUE,showWarnings=FALSE),v)
 status<-function(v)writeLines(v,fp(out,"STATUS.txt"))
 status("RUNNING");ok<-FALSE;on.exit(if(!ok)status("STOPPED - ignore partial outputs"),add=TRUE)
 logit<-function(...){v<-paste(format(Sys.time(),"%T"),paste0(...,collapse=""));message(v);cat(v,"\n",file=fp(out,"log.txt"),append=TRUE)}
 wr<-function(d,n,f=td){write.csv(d,fp(f,paste0(n,".csv")),row.names=FALSE,fileEncoding="UTF-8",na="NA")}
 rb<-function(x){q<-do.call(rbind,unname(x));rownames(q)<-NULL;q}
 logit("Stage 2.2  ",out)
 rec<-read.table(header=FALSE,sep="|",col.names=c("item","md5","url"),text="
2|5dd787d47ac026bfb03bd9cf33cee3f1|https://pmc-oa-opendata.s3.amazonaws.com/PMC13396677.1/41467_2026_74037_MOESM9_ESM.xlsx
3|9c07a535e443bc32615678b134035ea7|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE229nnn/GSE229418/suppl/GSE229418_norm_countsXde.txt.gz
8|735dc4342782f4810361fe6dc4debcbd|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165306/suppl/GSE165306_Bulk_counts.csv.gz
9|7e7458cc64d75c93f3529935745dc8b2|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165306/suppl/GSE165306_Bulk_microglia_covariates.csv.gz
11|9ab29a8eb8da27331b5ea9bfac24f9d3|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE327nnn/GSE327618/suppl/GSE327618_genes.count_table.integer.GEO_renamed.txt.gz
19|648c5bcf0aba7653c2ec728ecf731239|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE331nnn/GSE331306/suppl/GSE331306_BULK-RNA-seq_Processed_data_file.xlsx
21|6a9876a68e7bcf36f4aa458ab0785a6e|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE331nnn/GSE331306/soft/GSE331306_family.soft.gz
23|28060f69c335fa1342a4bb2088bb764d|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE327nnn/GSE327618/soft/GSE327618_family.soft.gz
24|6761955de9c06c380353fe229afa6068|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE229nnn/GSE229418/soft/GSE229418_family.soft.gz
25|8ae93b79cdfd44c2d9359c127e42632f|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165306/soft/GSE165306_family.soft.gz
30|6b8f54b1aed7460c80092b9c2f881e03|https://pmc-oa-opendata.s3.amazonaws.com/PMC8140091.1/41467_2021_23111_MOESM16_ESM.xlsx
7|e7f526b168928839f36cf61bda424443|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165306/suppl/GSE165306_Bulk_RNA_Small_Molecule.csv.gz
10|2871aa83b887a08bd7007fee94cb1813|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165306/suppl/GSE165306_Single_Cell_Methoxy_raw_counts.csv.gz")
 rec$file<-basename(rec$url)
 findfile<-function(j){
   name<-rec$file[j];dest<-fp(cache,name)
   choices<-unique(fp(c(Sys.getenv("AD9_SOURCE",fp(root,"AD9_Stage2_2_Source")),cache,fp(root,"20_Stage2_1_Public_Eligibility_v1.0","cache")),name))
   valid<-function(p)file.exists(p)&&isTRUE(unname(tools::md5sum(p))==rec$md5[j])
   for(p in choices)if(valid(p))return(p)
   if(file.exists(dest)||Sys.getenv("AD9_OFFLINE","NO")=="YES")return(NA_character_)
   tmp<-tempfile(tmpdir=cache);on.exit(unlink(tmp))
   for(k in 1:3){
    rc<-try(download.file(rec$url[j],tmp,mode="wb",method="libcurl",quiet=TRUE),silent=TRUE)
    if(isTRUE(rc==0)&&valid(tmp)&&file.rename(tmp,dest))return(dest)
    Sys.sleep(k)
   }
   NA_character_
 }
 paths<-vapply(seq_len(nrow(rec)),findfile,"")
 rec$verified<-!is.na(paths);rec$bytes<-file.size(paths)
 wr(rec,"00_sources");ck(all(rec$verified),paste("缺失或与冻结的 MD5 不符，可使用完整包内的数据目录",paste(rec$file[!rec$verified],collapse=" ")))
 file22<-function(i)paths[match(i,rec$item)]
 matrix22<-function(i,sep="\t"){
   f<-gzfile(file22(i),"rt",encoding="UTF-8");on.exit(close(f))
   read.table(f,header=TRUE,sep=sep,quote="\"",comment.char="",check.names=FALSE,na.strings="",stringsAsFactors=FALSE)
 }
 meta22<-function(i){
   f<-gzfile(file22(i),"rt",encoding="UTF-8");on.exit(close(f))
   u<-readLines(f,warn=FALSE);u<-u[cumsum(startsWith(u,"^SAMPLE"))>0]
   rb(lapply(split(u,cumsum(startsWith(u,"^SAMPLE"))),function(r){
     at<-function(prefix){a<-r[startsWith(r,prefix)];if(!length(a))return("");substring(a[1],nchar(prefix)+1)}
     data.frame(GSM=at("!Sample_geo_accession = "),title=at("!Sample_title = "),desc=at("!Sample_description = "),age=at("!Sample_characteristics_ch1 = time: "),genotype=at("!Sample_characteristics_ch1 = genotype: "))
   }))
 }
 # 仅解析以上通过 MD5 核验的指定工作簿，不需要本机 Excel
 xml<-function(i,s){
   z<-unzip(file22(i),list=TRUE);n<-z$Length[match(s,z$Name)];ck(is.finite(n))
   con<-unz(file22(i),s,open="rb");on.exit(close(con))
   a<-rawToChar(readBin(con,"raw",n=n));Encoding(a)<-"UTF-8";a
 }
 sheet<-function(i,n)xml(i,paste0("xl/worksheets/sheet",n,".xml"))
 words<-function(i){
   ss<-xml(i,"xl/sharedStrings.xml")
   s<-regmatches(ss,gregexpr("<si><t[^>]*>[^<]*</t></si>",ss,perl=TRUE))[[1]]
   sub("^<si><t[^>]*>","",sub("</t></si>$","",s))
 }
 readD<-function(){
   v<-words(19);ck(length(v)==35419L)
   rows<-strsplit(sheet(19,1),"<row ",fixed=TRUE)[[1]][-c(1,2)]
   ck(length(rows)==17696L)
   col<-function(letter){
     pat<-paste0('<c r="',letter,'[0-9]+"[^>]*><v>[^<>]+</v>')
     a<-regmatches(rows,regexpr(pat,rows,perl=TRUE))
     ck(length(a)==length(rows));s<-as.numeric(sub('</v>$','',sub('^.*<v>','',a)))
     ck(all(is.finite(s)));s
   }
   genes<-v[col("C")+1L];q<-vapply(LETTERS[16:21],col,numeric(length(rows)))
   dimnames(q)<-list(genes,sub('^read_count_','',v[16:21]))
   ck(!anyDuplicated(genes)&&identical(colnames(q),c("AB_1","AB_2","AB_3","KO_1","KO_2","KO_4")))
   ck(identical(as.numeric(q["Mme",]),c(7,14,5,118,115,23)))
   q
 }
 logit("13 verified files. Parsing RNA matrices.")
 a<-matrix22(8,",");m<-matrix22(9,",");b<-matrix22(3);c0<-matrix22(11);d<-readD()
 A<-as.matrix(a[,-1]);rownames(A)<-a[[1]];rm(a)
 B<-as.matrix(b[,grep("_logRPKM$",names(b))]);rownames(B)<-b$GeneID
 C<-as.matrix(c0[,-1]);rownames(C)<-sub("[.][0-9]+$","",c0[[1]])
 D<-d
 ck(identical(c(dim(A),dim(B),dim(C),dim(D)),as.integer(c(52459,72,17951,16,21853,9,17696,6))))
 ck(all(A==floor(A))&&all(C==floor(C))&&any(D!=floor(D)))
 for(v in list(A,B,C,D))ck(!anyDuplicated(rownames(v))&&!anyDuplicated(colnames(v))&&all(is.finite(v)))
 ck(min(A,C,D)>=0);ck(setequal(m[[2]],colnames(A)));m<-m[match(colnames(A),m[[2]]),]
 ma<-meta22(25);mb<-meta22(24);mc<-meta22(23);md<-meta22(21)
 mc$desc<-sub("^WT_Veh([0-9])$","WT_Veh_\\1",sub("^Library name: ","",mc$desc))
 md$desc<-sub("^Library name: ","",md$desc)
 align<-function(X,L,key="desc"){
   ck(all(colnames(X)%in%L[[key]])&&!anyDuplicated(L[[key]]));R<-L[match(colnames(X),L[[key]]),]
   ck(!anyDuplicated(R$GSM)&&all(nzchar(R$GSM)));R
 }
 ma<-align(A,ma,"title");mb<-align(B,mb);mc<-align(C,mc);md<-align(D,md)
 ck(identical(table(mb$age)[["6 months old mice"]],9L))
 ga<-paste0(m$Age,"m_",m$Region,"_",m$Genotype,"_",m$MeXO4)
 gb<-sub("[0-9]+_logRPKM$","",colnames(B));gc0<-sub("_[0-9]$","",colnames(C));gd<-sub("_[0-9]$","",colnames(D))
 ck(all((gb=="WT")==startsWith(mb$age,"2 ")))
 ck(all(grepl("CD31",md$title)==(gd=="KO")), "CD31 group labels mismatch")
 ck(all(grepl("QA-injected",mc$title)==(gc0=="5xFAD_QA")))
 studies<-c(A="GSE165306",B="GSE229418",C="GSE327618",D="GSE331306")
 xs<-list(A=A,B=B,C=C,D=D);groups<-list(A=ga,B=gb,C=gc0,D=gd);meta<-list(A=ma,B=mb,C=mc,D=md)
 gA<-m$Age==6 & m$Region=="Cx" & m$Genotype=="5xFAD"
 sel<-list(A=gA,B=gb!="WT",C=rep(TRUE,9),D=rep(TRUE,6))
 wr(rb(lapply(names(xs),function(k){
   X<-xs[[k]];l<-meta[[k]]
   data.frame(study=studies[[k]],GSM=l$GSM,sample=colnames(X),title=l$title,arm=groups[[k]],included=sel[[k]],
              age_source=if(k=="A")as.character(m$Age)else l$age,sex=if(k=="A")m$Sex else NA,run=if(k=="A")m$Run else NA,
              sum_count=if(k=="B")NA else colSums(X),n_nonzero=if(k=="B")NA else colSums(X>0),
              fractional_values=if(k=="B")NA else colSums(abs(X-round(X))>1e-7))
 })), "01_all_libraries")
 genes<-c("Nampt","Kynu","Haao","Qprt")
 sets<-list(Recognition=c("Trem2","Cd36","Msr1","Lrp1"),Engulfment=c("Fcer1g","Itgam","Itgb2"),
            Lysosome=c("Ctsd","Ctsb","Ctsl","Lamp1","Lamp2"),Autophagy=c("Tfeb","Atg5","Atg7","Becn1"),
            Maturation=c("Rab5a","Rab7","Vps11","Vps16","Vps18","Vps33a"),
            PE_set=c("Gabarap","Etnk1","Selenoi"),Core=c("Ctsb","Ctsl","Lamp1","Lamp2"))
 panel<-unique(c(genes,unlist(sets),c("Mme","Pecam1","Ide","Ece2","Apoe","Axl","Itgax","Clec7a","P2ry12","Tmem119","Cx3cr1","Hexb")))
 # 只以稳定 ID 传递符号，GSE229418 非单义符号不合并。Mme 由 MGI:97004 交叉核实。
 one<-!duplicated(b$Symbol)&!duplicated(b$Symbol,fromLast=TRUE)&!is.na(b$Symbol)
 bkey<-setNames(b$GeneID[one],b$Symbol[one]);ck(!"Mme"%in%names(bkey))
 ckey<-c(bkey,Mme="ENSMUSG00000027820")
 keymap<-data.frame(gene=panel,B_id=unname(bkey[panel]),C_id=unname(ckey[panel]),C_present=ckey[panel]%in%rownames(C),
                     C_source=ifelse(panel=="Mme","MGI:97004 / MMRRC","GSE229418 GeneID-Symbol, one-to-one"))
 wr(keymap,"02_keymap")
 inv<-setNames(names(ckey),ckey)
 sym<-list(A=rownames(A),B=as.character(b$Symbol),C=unname(inv[rownames(C)]),D=rownames(D))
 # 每组按本研究入模样本独立归一化。主效应均为第二组减第一组。
 nm<-c("Nampt","Kynu","Haao","Qprt","D14","D34")
 pri<-c(nm,names(sets));allout<-unique(c(panel,"M3","D14","D34",names(sets)))
 make<-function(k,idx,arm,zlabels){
   X<-xs[[k]][,idx,drop=FALSE];G<-factor(arm[idx],levels=zlabels)
   ck(!anyNA(G)&&min(table(G))>=2);L<-ncol(X)
   if(k=="B"){
     pass<-apply(X,1,sd)>1e-8; Z<-X[pass,,drop=FALSE];eff<-rep(NA_real_,L);nf<-eff
   }else{
     pass<-edgeR::filterByExpr(X,group=G)
     x<-X[pass,,drop=FALSE];nf<-edgeR::calcNormFactors(x,method="TMM")
     eff<-colSums(x)*nf;Z<-edgeR::cpm(x,lib.size=eff,log=TRUE,prior.count=2)
   }
   rr<-match(panel,sym[[k]])
   ck(all(vapply(panel,function(g)sum(sym[[k]]==g,na.rm=TRUE)<=1,logical(1))))
   p0<-!is.na(rr)&pass[rr]; rr0<-match(rownames(X)[rr],rownames(Z))
   R<-Z[rr0,,drop=FALSE];rownames(R)<-panel
   z<-function(v)if(any(!is.finite(v))||sd(v)<1e-8)rep(NA_real_,length(v))else as.numeric(scale(v))
   std<-t(apply(R,1,z));colnames(std)<-colnames(X)
   vals<-matrix(NA_real_,length(allout),L,dimnames=list(allout,colnames(X)))
   vals[panel,]<-R
   vals["M3",]<-z(colMeans(std[c("Kynu","Haao"),,drop=FALSE]))
   vals["D34",]<-vals["M3",]-std["Qprt",]
   vals["D14",]<-std["Nampt",]-std["Qprt",]
   gates<-list()
   for(j in names(sets)){
     u<-sets[[j]]; use<-u[is.finite(std[u,1])]
     req<-if(j=="Core")4 else max(2,ceiling(length(u)/2))
     if(length(use)>=req)vals[j,]<-z(colMeans(std[use,,drop=FALSE]))
     gates[[j]]<-data.frame(set=j,defined=paste(u,collapse=" "),required=req,eligible=paste(use,collapse=" "),scored=is.finite(vals[j,1]))
   }
   cov<-data.frame(row.names=NULL,gene=panel,id=rownames(X)[rr],present=!is.na(rr),eligible=p0,
      nonzero=if(k=="B")NA else rowSums(X[rr,,drop=FALSE]>0))
   qc<-data.frame(sample=colnames(X),group=G,rows=nrow(X),eligible=sum(pass),TMM=nf,effective=eff,
            median_correlation=apply(replace(cor(Z),diag(TRUE,L),NA),2,median,na.rm=TRUE))
   list(G=G,vals=vals,Z=Z,pass=pass,qc=qc,gate=rb(gates),coverage=cov,idx=idx,k=k)
 }
 # 批量拟合只使用 RNA 的表达矩阵。对于 A/B，工作独立假设下的统计仅供参考。
 stud<-list(A=make("A",gA,m$MeXO4,c("-","+")),B=make("B",sel$B,gb,c("XO4n","XO4p")),
    C=make("C",sel$C,gc0,c("5xFAD_Veh","5xFAD_QA","WT_Veh")),D=make("D",sel$D,gd,c("AB","KO")))
 ck(identical(as.integer(unlist(lapply(stud,function(a)table(a$G)))),c(7L,7L,5L,4L,3L,3L,3L,3L,3L)))
 label<-function(k)if(k%in%c("A","B"))"library model only, animal link unknown" else "small-sample exploratory"
 combine<-function(n)rb(lapply(names(stud),function(k)data.frame(study=studies[[k]],stud[[k]][[n]])))
 wr(combine("qc"),"03_QC");wr(combine("gate"),"04_proxy_sets");wr(combine("coverage"),"05_gene_gate")
 wr(rb(lapply(stud,function(s)data.frame(study=studies[[s$k]],sample=colnames(s$vals),group=s$G,t(s$vals),check.names=FALSE))),"06_expression_and_scores")
 bh<-function(p,n=length(p)){q<-rep(NA_real_,length(p));i<-is.finite(p);if(any(i))q[i]<-p.adjust(p[i],method="BH",n=n);q}
 # 标量模型只用普通 t。计算自由度前检查秩；不填补不可估结果。
 blank<-setNames(rep(NA_real_,5),c("estimate","se","lo","hi","p"))
 ols<-function(y,X,i=2){
   if(anyNA(y)||anyNA(X)||nrow(X)<=ncol(X))return(blank)
   fit<-lm.fit(X,y);if(fit$rank<ncol(X))return(blank)
   df<-fit$df.residual;b<-fit$coefficients[[i]];se<-sqrt(sum(fit$residuals^2)/df*solve(crossprod(X))[i,i])
   if(!is.finite(se)||se<1e-12)return(blank)
   v<-qt(.975,df)*se;setNames(c(b,se,b-v,b+v,2*pt(-abs(b/se),df)),names(blank))
 }
 fitOne<-function(s){
   X<-model.matrix(~G,data=data.frame(G=s$G));k<-s$k;Y<-s$Z
   e<-limma::eBayes(limma::lmFit(Y,X),trend=TRUE,robust=TRUE)
   b<-e$coefficients[,2];se<-e$stdev.unscaled[,2]*sqrt(e$s2.post);h<-qt(.975,e$df.total)*se
   mm<-data.frame(feature=rownames(Y),symbol=sym[[k]][s$pass],estimate=b,se=se,lo=b-h,hi=b+h,p=e$p.value[,2],q_genome=bh(e$p.value[,2]))
   cc<-gzfile(fp(ge,paste0(studies[[k]],"_model.csv.gz")),"wt")
   tryCatch(write.csv(mm,cc,row.names=FALSE),finally=close(cc))
   x1<-s$G==levels(s$G)[1];x2<-s$G==levels(s$G)[2]
   tab<-rb(lapply(allout,function(g){
     y<-s$vals[g,];p<-ols(y,X);gene<-g%in%panel;fdr<-NA
     if(gene && !anyNA(y)){
       ii<-which(!is.na(mm$symbol)&mm$symbol==g);ck(length(ii)==1)
       pp<-unlist(mm[ii,names(blank)],use.names=FALSE);ck(abs(pp[1]-p[[1]])<1e-7)
       p<-setNames(pp,names(blank));fdr<-mm$q_genome[ii]
     }
     li<-vapply(seq_along(y),function(j)ols(y[-j],X[-j,,drop=FALSE])[[1]],0.0)
     data.frame(study=studies[[k]],scope=label(k),feature=g,model=if(gene)"limma-trend"else"OLS",
       units=if(gene)if(k=="B")"submitted logRPKM"else"log2 CPM"else if(g%in%c("D34","D14"))"difference of z scores"else"study z score",
       reference=levels(s$G)[1],target=levels(s$G)[2],n_ref=sum(x1),n_target=sum(x2),
       ref_mean=mean(y[x1]),target_mean=mean(y[x2]),as.data.frame(as.list(p)),q_genome=fdr,
       loo_min=min(li),loo_max=max(li),loo_same_sign=sum(sign(li)==sign(p[[1]])),loo_n=length(li))
   }))
   tab
 }
 logit("Fitting four studies.")
 co<-rb(lapply(stud,fitOne))
 fam<-function(f,n){
   a<-co[co$feature%in%f,];ck(nrow(a)==n);a$q_BH<-bh(a$p,n);a$family_n<-n;a
 }
 br<-fam(nm,24);pr<-fam(names(sets),28)
 wr(br,"07_branch_BH24");wr(pr,"08_proxy_BH28");wr(co,"09_all_effects")
 # 组内条件关联。先去除每个组的均值，再评估同组文库偏差之间的联系。
 link<-rb(lapply(stud,function(s)rb(lapply(c("Nampt","D14"),function(g){
   X<-model.matrix(~G,data=data.frame(G=s$G));x<-s$vals[g,];y<-s$vals["Core",];a<-cbind(X,x)
   p<-ols(y,a,ncol(a));good<-all(is.finite(p))
   li<-vapply(seq_along(y),function(j)ols(y[-j],a[-j,,drop=FALSE],ncol(a))[[1]],0.0)
   data.frame(study=studies[[s$k]],exposure=g,n=length(y),as.data.frame(as.list(p)),
     residual_r=if(good)cor(lm.fit(X,y)$residuals,lm.fit(X,x)$residuals)else NA,
     loo_min=min(li),loo_max=max(li),scope=label(s$k))
 }))))
 link$q_BH8<-bh(link$p,8);wr(link,"10_slope_core_BH8")
 # 有效测序文库固定后的逐库影响；所有主模型额外逐库重做筛选、TMM 和标准化。
 loo<-list()
 for(k in names(stud)){
   s<-stud[[k]];G<-s$G
   for(j in seq_along(G)){
    i<-which(sel[[k]]);i<-i[-j];t<-sel[[k]];t[]<-FALSE;t[i]<-TRUE
    arm<-if(k=="A")m$MeXO4 else groups[[k]]
    u<-make(k,t,arm,levels(G));vx<-model.matrix(~G,data=data.frame(G=u$G))
    loo[[length(loo)+1]]<-data.frame(study=studies[[k]],omitted=colnames(s$vals)[j],feature=pri,
       fixed=apply(s$vals[pri,-j],1,function(y)ols(y,vx)[[1]]),
       refit=apply(u$vals[pri,],1,function(y)ols(y,vx)[[1]]))
   }
 }
 loo<-rb(loo);wr(loo,"11_leave_one_library")
 diff0<-function(s,name,ref=1,to=2,X=model.matrix(~G,data=data.frame(G=s$G)),coef=2){
   v<-s$vals
   data.frame(study=studies[[s$k]],check=name,feature=rownames(v),
     n_reference=sum(s$G==levels(s$G)[ref]),n_target=sum(s$G==levels(s$G)[to]),
     estimate=if(coef==0)rowMeans(v[,s$G==levels(s$G)[to],drop=FALSE])-rowMeans(v[,s$G==levels(s$G)[ref],drop=FALSE]) else apply(v,1,function(y)ols(y,X,coef)[[1]]))
 }
 tmp<-data.frame(G=stud$A$G,sex=factor(m$Sex[gA]),batch=factor(m$Run[gA]))
 XX<-model.matrix(~G+sex+batch,tmp);ck(qr(XX)$rank==ncol(XX))
 a4<-make("A",m$Age==4&m$Region=="Cx"&m$Genotype=="5xFAD",m$MeXO4,c("-","+"))
 a6<-make("A",m$Age==6&m$Region=="Cx",ifelse(m$Genotype=="WT","WT",m$MeXO4),c("WT","-","+"))
 ar<-make("A",gA&m$Run==4,m$MeXO4,c("-","+"))
 sens<-rb(list(diff0(stud$A,"6m plus-minus with sex/run",X=XX),diff0(ar,"6m Run4 only"),diff0(a4,"4m plus-minus"),
     diff0(a6,"6m negative versus WT"),diff0(a6,"6m positive versus WT",1,3,coef=0),
     diff0(stud$C,"5xFAD vehicle versus WT vehicle",3,1,coef=0)))
 wr(sens,"12_secondary_contrasts")
 # 枚举最大一一匹配。错配仅作为极端敏感性，不作身份恢复或选择检验。
 perms<-function(v){
   if(length(v)==1L)return(matrix(v,nrow=1))
   do.call(rbind,lapply(v,function(j)cbind(j,perms(v[v!=j]))))
 }
 gridstat<-function(a,b,P){
   n<-length(a);d<-matrix(a,ncol=n,nrow=nrow(P),byrow=TRUE)-matrix(b[P],nrow=nrow(P))
   av<-rowMeans(d);se<-sqrt(rowSums((d-av)^2)/(n-1)/n);t<-qt(.975,n-1)
   data.frame(delta=av,low=av-t*se,high=av+t*se,p=2*pt(-abs(av/se),df=n-1),positive=rowSums(d>0))
 }
 bound<-rb(lapply(stud[1:2],function(s){
   b<-s$G==levels(s$G)[1];P<-perms(seq_len(sum(b)))[,seq_len(sum(!b)),drop=FALSE]
   rb(lapply(pri,function(g){
     x<-s$vals[g,];v<-gridstat(x[!b],x[b],P)
     data.frame(study=studies[[s$k]],feature=g,assignments=nrow(P),pairs=sum(!b),difference_min=min(v$delta),difference_max=max(v$delta),
       positive_min=min(v$positive),positive_max=max(v$positive),extreme_lower=min(v$low),extreme_upper=max(v$high))
   }))
 }))
 wr(bound,"13_hypothetical_matching_bounds")
 # 强制使用相同基因重新评估 A 和 B 的功能方向
 common<-rb(lapply(names(sets),function(j){
   v<-sets[[j]];u<-Reduce(intersect,lapply(stud[1:2],function(s)v[is.finite(s$vals[v,1])]))
   ok<-length(u)>=if(j=="Core")4 else max(2,ceiling(length(v)/2))
   rb(lapply(stud[1:2],function(s){
     y<-if(ok)as.numeric(scale(colMeans(t(scale(t(s$vals[u,,drop=FALSE]))))))else rep(NA_real_,length(s$G))
     data.frame(study=studies[[s$k]],set=j,genes=paste(u,collapse=" "),estimate=ols(y,model.matrix(~G,data=data.frame(G=s$G)))[[1]])
   }))
 }))
 wr(common,"14_same_genes_AB")
 omit<-rb(lapply(stud,function(s){
  u<-sets$Core
  rb(lapply(u,function(g){
   x<-s$vals[setdiff(u,g),];y<-as.numeric(scale(colMeans(t(scale(t(x))))))
   data.frame(study=studies[[s$k]],removed=g,estimate=ols(y,model.matrix(~G,data=data.frame(G=s$G)))[[1]])
  }))
 }))
 wr(omit,"15_core_minus_one")
 # 诊断性检查。3+3 独立单元在固定变换下只有 20 种组别分配。只给出尾部比例。
 exact6<-rb(lapply(stud[3:4],function(s){
   ii<-which(as.integer(s$G)<=2); gg<-as.integer(s$G)[ii]
   cmb<-combn(6,3)
   rb(lapply(unique(c(pri,"Mme","Gabarap","Etnk1","Selenoi")),function(j){
     v<-s$vals[j,ii];dif<-mean(v[gg==2])-mean(v[gg==1])
     nul<-apply(cmb,2,function(i)mean(v[i])-mean(v[-i]))
     data.frame(study=studies[[s$k]],feature=j,estimate=dif,assignments=ncol(cmb),tail_fraction=mean(abs(nul)>=abs(dif)-1e-10))
   }))
 }))
 wr(exact6,"16_three_vs_three_fixed_label_check")
 # 给出原始目标数和阈值失败情况。不得用未通过的原值构造 D14 或 D34。
 tar<-rb(lapply(stud,function(s){
   k<-s$k;X<-xs[[k]][,sel[[k]],drop=FALSE]
   z<-X[match(panel,sym[[k]]),,drop=FALSE]
   data.frame(study=studies[[k]],sample=rep(colnames(X),each=length(panel)),
     group=rep(s$G,each=length(panel)),feature=panel,input=as.vector(z),eligible=s$coverage$eligible,
     scale=if(k=="B")"deposited logRPKM"else if(k=="D")"read_count, may be fractional"else"count")
 }))
 wr(tar,"17_untransformed_targets")
 # 同一研究的甲氧基标记单细胞。没有独立动物键，不做细胞水平检验。
 logit("Descriptive single-cell and iMGL checks.")
 sct<-matrix22(10,",");sc<-as.matrix(sct[,-1]);rownames(sc)<-sct[[1]]
 cl<-sub("_[^_]+$","",colnames(sc));ck(identical(as.integer(table(cl)),c(139L,110L,458L,284L)))
 ck(!anyDuplicated(colnames(sc))&&!anyDuplicated(rownames(sc))&&min(sc)>=0&&min(colSums(sc))>0)
 scinfo<-rb(lapply(sort(unique(cl)),function(g){
   xx<-sc[,cl==g];den<-colSums(xx);v<-xx[match(panel,rownames(xx)),]
   data.frame(group=g,cells=ncol(xx),median_umi=median(den),median_genes=median(colSums(xx>0)),gene=panel,
      present=panel%in%rownames(sc),detected=rowSums(v>0),fraction=rowMeans(v>0),pooled_cpm=1e6*rowSums(v)/sum(den),row.names=NULL)
 }))
 wr(scinfo,"18_single_cell_descriptive")
 ig<-matrix22(7,",");ic<-as.matrix(ig[,5:16]);ck(nrow(ic)==60504&&ncol(ic)==12&&all(ic>=0))
 ia<-sub("_[1-4]_.*$","",colnames(ic));ck(all(table(ia)==4L))
 ii<-which(!is.na(ig$Gene.Name)&ig$Gene.Name%in%toupper(genes));ck(length(ii)==4&&!anyDuplicated(ig$Gene.Name[ii]))
 ip<-edgeR::filterByExpr(ic,group=ia);x<-ic[ip,];ef<-colSums(x)*edgeR::calcNormFactors(x)
 im<-edgeR::cpm(ic[ii,],log=TRUE,lib.size=ef,prior.count=2)
 igout<-rb(lapply(seq_len(ncol(ic)),function(j)data.frame(condition=ia[j],column=colnames(ic)[j],gene=ig$Gene.Name[ii],
    input=ic[ii,j],eligible=ip[ii],log2CPM=ifelse(ip[ii],im[,j],NA))))
 wr(igout,"19_iMGL_compound_context")
 # 精确工作表坐标，禁止将不同实验按编号关联。
 val<-function(x,cell){
   pat<-paste0('<c r="',cell,'"[^>]*><v>([^<>]+)</v>')
   hit<-regmatches(x,regexec(pat,x,perl=TRUE))[[1]]
   ck(length(hit)==2,paste("unexpected cell",cell))
   v<-as.numeric(hit[2]);ck(is.finite(v));v
 }
 vals<-function(x,addr)unname(vapply(addr,function(z)val(x,z),0.0))
 logit("Source Data audit: uptake, washout, and MME readouts.")
 sx<-sheet(30,17)
 up<-rb(lapply(1:3,function(i){
   rr<-if(i==1)10:12 else 3:6
   cc<-if(i==3)c("D","E")else c("B","C")
   loc<-as.vector(outer(rr,cc,function(a,b)paste0(b,a)))
   data.frame(source="Grubman Fig. 4d",assay=c("fAbeta","E_coli","Synaptosomes")[i],cell=loc,
      fraction=rep(c("XO4+","XO4-"),each=length(rr)),printed_row=rr,percent=vals(sx,loc))
 }))
 ck(nrow(up)==22&&all(up$percent>=0&up$percent<=100))
 wr(up,"20_Grubman_source_4d")
 fa<-rb(lapply(c("fAbeta","E_coli","Synaptosomes"),function(g){
   d<-up[up$assay==g,];a<-d$percent[d$fraction=="XO4+"];b<-d$percent[d$fraction=="XO4-"]
   n<-length(a);P<-perms(seq_len(n));v<-gridstat(a,b,P)
   paired<-t.test(a,b,paired=TRUE);unpaired<-t.test(a,b,var.equal=TRUE)
   data.frame(substrate=g,animals=n,mean_plus=mean(a),mean_minus=mean(b),difference_pp=mean(a-b),
     paired_t_as_printed=paired$p.value,printed_low=paired$conf.int[1],printed_high=paired$conf.int[2],
     paired_min=min(v$p),paired_max=max(v$p),assignments=nrow(P),
     sign_as_printed=binom.test(sum(a>b),sum(a!=b))$p.value,unpaired_equal_var=unpaired$p.value,
     published_figure_p=c(fAbeta=.0233,E_coli=.0027,Synaptosomes=9.2e-7)[[g]])
 }))
 wr(fa,"21_Grubman_test_reconciliation")
 ga0<-up[up$assay=="fAbeta",];P<-perms(1:3)
 wr(cbind(negative_rows=apply(P+9,1,paste,collapse=","),gridstat(ga0$percent[1:3],ga0$percent[4:6],P)),"22_fAbeta_all_pairings")
 # CD31 Fig. 3G/H。各测定单独计算组均值之比，非单分子动力学。
 sx<-sheet(2,3)
 dat<-rb(lapply(1:2,function(k)rb(lapply(1:4,function(j){
   addr<-paste0(LETTERS[3:8],c(33,42)[k]+j)
   data.frame(panel=c("3G","3H")[k],assay=c("Fluorescence","ELISA")[k],time_h=3*(j-1),cell=addr,
      arm=rep(c("WT","CD31-KD"),each=3),experiment=rep(1:3,2),relative_signal=vals(sx,addr))
 }))))
 ck(nrow(dat)==48&&min(dat$relative_signal)>0)
 wr(dat,"23_CD31_source_3GH")
 avg<-rb(lapply(split(dat,interaction(dat$assay,dat$arm)),function(q){
   z<-matrix(q$relative_signal,3,4);b<-colMeans(z);f<-b/b[1]
   ll<-sapply(1:3,function(i){x<-colMeans(z[-i,]);x/x[1]})
   data.frame(assay=q$assay[1],arm=q$arm[1],time=0:3*3,mean_signal=b,remaining=f,
    loo_min=apply(ll,1,min),loo_max=apply(ll,1,max),AUC_0_9h=sum(diff(0:3*3)*(f[-1]+f[-4])/2))
 }))
 wr(avg,"24_CD31_time_AUC")
 cd<-rb(lapply(unique(avg$assay),function(z){
   u<-avg[avg$assay==z & avg$time==9,];a<-u[u$arm=="WT",];b<-u[u$arm=="CD31-KD",]
   data.frame(assay=z,WT9=a$remaining,KD9=b$remaining,gap_pp=100*(b$remaining-a$remaining),
     AUC_WT=a$AUC_0_9h,AUC_KD=b$AUC_0_9h,AUC_ratio=b$AUC_0_9h/a$AUC_0_9h)
 }))
 wr(cd,"25_CD31_9h")
 # 同一研究的 MME 蛋白、转录及 STAT3 抑制剂结果。分实验，不作配对。
 axs<-function(ws,s,panel,labs,cols,rows){
   addr<-as.vector(outer(rows,cols,function(a,b)paste0(b,a)))
   data.frame(panel=panel,outcome=s,arm=rep(labs,each=length(rows)),cell=addr,value=vals(ws,addr))
 }
 s4<-sheet(2,4);s5<-sheet(2,5);lab<-c("WT","CD31-KD");l5<-c("WT","KD+vehicle","KD+Stattic")
 orth<-rb(list(axs(s4,"MME protein","4L",lab,c("B","C"),46:48),axs(s4,"Mme RNA","4M",lab,c("E","F"),46:48),
          axs(s5,"MME protein","5F",l5,c("S","T","U"),5:7),axs(s5,"pSTAT3","5F",l5,c("S","T","U"),11:13),
          axs(s5,"STAT3","5F",l5,c("S","T","U"),17:19)))
 wr(orth,"26_CD31_MME_STAT3_source")
 wr(aggregate(value~panel+outcome+arm,orth,mean),"27_CD31_MME_STAT3_means")
 # 查看测序深度差异后加入的描述性复核。零超几何概率给出等深度抽取后期望检出率。
 dep<-colSums(sc)
 depgroup<-c("6M_5xFAD_XO4_minus","6M_5xFAD_XO4_plus")
 rare<-rb(lapply(c(600,1000,2000),function(depth)rb(lapply(depgroup,function(g){
    jj<-which(cl==g&dep>=depth);n<-dep[jj];u<-intersect(c(genes,sets$Core),rownames(sc))
    rb(lapply(u,function(j){
      h<-sc[j,jj];q<-phyper(0,h,n-h,depth,lower.tail=FALSE)
      data.frame(arm=g,target_UMI=depth,gene=j,cells=length(n),observed=mean(h>0),expected=mean(q))
    }))
 }))))
 wr(rare,"28_posthoc_equal_UMI")
 # 评分与相近表达均值/离散度四基因集的经验比较，仅用于判断背景，非置换 P 值。
 set.seed(20261220);Brep<-5000
 bg<-list();bgs<-list()
 for(k in names(stud)){
   s<-stud[[k]];z<-s$Z;v<-sym[[k]][s$pass];q<-match(sets$Core,v)
   mean_expr<-rowMeans(z);sigma<-sqrt(rowSums((z-mean_expr)^2)/(ncol(z)-1))
   use<-which(sigma>1e-7 & !v%in%panel)
   a<-scale(cbind(mean_expr,log(pmax(sigma,1e-7))))
   nn<-lapply(q,function(j)use[order(rowSums(sweep(a[use,,drop=FALSE],2,a[j,],"-")^2))[1:100]])
   pick<-t(replicate(Brep,{ix<-integer();for(h in nn){pool<-setdiff(h,ix);ix<-c(ix,pool[sample.int(length(pool),1)])};ix}))
   z0<-(z-mean_expr)/sigma
   comp<-Reduce("+",lapply(1:4,function(j)z0[pick[,j],,drop=FALSE]))/4
   u<-as.integer(s$G)
   delta<-rowMeans(comp[,u==2])-rowMeans(comp[,u==1])
   delta<-delta/sqrt(rowSums((comp-rowMeans(comp))^2)/(ncol(z)-1))
   obs<-pr$estimate[pr$study==studies[[k]]&pr$feature=="Core"]
   raw<-colMeans(z[q,])
   bgs[[k]]<-data.frame(study=studies[[k]],observed=obs,mean_log_difference=mean(raw[u==2])-mean(raw[u==1]),
    min_target_minus_max_ref=min(s$vals["Core",u==2])-max(s$vals["Core",u==1]),
    q025=quantile(delta,.025),median=median(delta),q975=quantile(delta,.975),
    absolute_at_least_observed=sum(abs(delta)>=abs(obs)),draws=Brep,background_share=mean(abs(delta)>=abs(obs)))
   bg[[k]]<-data.frame(study=studies[[k]],draw=seq_len(Brep),delta=delta)
 }
 bg<-rb(bg);bgs<-rb(bgs)
 wr(bgs,"29_posthoc_background");wr(bg,"30_posthoc_background_draws")
 # 补充比较每个组内 NAMPT-D14 回归的秩敏感性。保留配对与组别的不确定性。
 rankcor<-rb(lapply(stud,function(s)rb(lapply(c("Nampt","D14"),function(g){
   X<-model.matrix(~G,data=data.frame(G=s$G))
   y<-s$vals["Core",];x<-s$vals[g,]
   r<-function(u)ave(u,s$G,FUN=rank)
   a<-if(all(is.finite(x)))cor(lm.fit(X,r(x))$residuals,lm.fit(X,r(y))$residuals)else NA_real_
   data.frame(study=studies[[s$k]],feature=g,within_group_rank_r=a)
 }))))
 wr(rankcor,"31_posthoc_within_group_ranks")

 # 追加元数据复核。主分组沿用 GEO 标题、文库名和论文。保留全部原始字段。
 tags<-rb(lapply(names(meta),function(k){
   L<-meta[[k]]
   data.frame(study=studies[[k]],GSM=L$GSM,title=L$title,matrix_col=colnames(xs[[k]]),
    genotype_SOFT=L$genotype,time_SOFT=L$age,arm=groups[[k]],
    conflict_in_CD31=k=="D"&grepl("CD31",L$title)&L$genotype!="CD31-knockdown")
 }))
 ck(identical(tags$GSM[tags$conflict_in_CD31],c("GSM9743655","GSM9743656")))
 wr(tags,"32_SOFT_reconciliation")
 logit("Caution: CD31 KD RNA assignments by title. Genotype entries disagree for KO_2 and KO_4.")
 # 仅看同时满足标题和字段的文库，敲低组仅 1 库，无推断。给出各库对基线均值之差。
 dd<-stud$D;wt<-dd$G=="AB";Dby<-rb(lapply(which(!wt),function(i){
   id<-colnames(dd$vals)[i];v<-dd$vals[c(pri,"Mme"),,drop=FALSE]
   data.frame(sample=id,genotype=meta$D$genotype[i],feature=rownames(v),estimate=v[,i]-rowMeans(v[,wt]),
    only_concordant=meta$D$genotype[i]=="CD31-knockdown",scale="fixed main transforms, n=1 vs three WT, descriptive")
 }))
 wr(Dby,"33_posthoc_KD_title_sensitivity")
 # TG1..TG4 配对只是假设的一个情景，TG5 仅阴性。所有排列另见表 13。
 bb<-stud$B;tagB<-meta$B$genotype[sel$B];ib<-which(bb$G=="XO4p");inb<-which(bb$G=="XO4n")
 ix<-inb[match(tagB[ib],tagB[inb])]
 ck(length(ix)==4&&!anyNA(ix));fr<-bb$vals[pri,ib]-bb$vals[pri,ix]
 wr(data.frame(feature=pri,as.data.frame(fr),mean_if_same_number=rowMeans(fr),
    status="unverified correspondence, descriptive"),"34_posthoc_same_TG_number")
 # GSE165306 两组各 4 雌 3 雄。另枚举性别一致的 7 对排列，仅作敏感性检查。
 sa<-stud$A;sa0<-m$Sex[gA];i1<-which(sa$G=="+");i0<-which(sa$G=="-")
 pp<-perms(i0);matchsex<-matrix(sa0[pp],ncol=length(i0))==matrix(sa0[i1],nrow=nrow(pp),ncol=length(i0),byrow=TRUE)
 useRows<-rowSums(matchsex)==max(rowSums(matchsex))
 hypA<-rb(lapply(pri,function(g){
   v<-sa$vals[g,];h0<-matrix(v[i1],nrow=nrow(pp),ncol=7,byrow=TRUE)-matrix(v[pp],ncol=7)
   z<-h0[useRows,,drop=FALSE];z[!matchsex[useRows,,drop=FALSE]]<-0
   n<-max(rowSums(matchsex));ad<-rowSums(z)/n
   data.frame(feature=g,n=n,assignments=sum(useRows),delta_min=min(ad),delta_max=max(ad),
    positive_min=min(rowSums(z>0)),positive_max=max(rowSums(z>0)))
 }))
 wr(hypA,"35_posthoc_sex_matched_subset")
 # 固定输入的结构、自洽性和未计算值检查
 ck(nrow(tags)==103&&sum(sel$A)+sum(sel$B)+sum(sel$C)+sum(sel$D)==38)
 ck(nrow(pr)==28&&nrow(br)==24&&nrow(link)==8&&nrow(loo)==38*length(pri))
 ck(all(abs(co$target_mean-co$ref_mean-co$estimate)<1e-7,na.rm=TRUE))
 ck(all(is.na(br$q_BH)==is.na(br$p))&&all(is.na(pr$q_BH)==is.na(pr$p)))
 ck(nrow(bg)==20000&&nrow(up)==22&&nrow(orth)==39&&nrow(dat)==48)

 # 额外表型复核，未纳入预先设定的转录检验。脑内负荷和斑块邻近细胞数
 # 不能直接替代清除速率。每种表型单独复核，不按工作表行号配对。
 invivo<-function(panel,name,unit,cols,rr1,rr2=rr1){
   a<-paste0(cols[1],rr1);b<-paste0(cols[2],rr2)
   data.frame(panel=panel,measure=name,unit=unit,cell=c(a,b),
     group=rep(c("5xFAD-WT","CD31-KD_5xFAD"),c(length(a),length(b))),value=vals(sx,c(a,b)))
 }
 path<-rb(list(invivo("3B","ThS","area percent",c("C","D"),5:11,5:10),
     invivo("3C","Abeta1-40","pg per 100 ug brain",c("C","D"),16:21),
     invivo("3C","Abeta1-42","pg per 100 ug brain",c("F","G"),16:21),
     invivo("3E","nearby_microglia","mean within 25 um",c("C","D"),26:28)))
 wr(path,"36_posthoc_CD31_brain_source")
 effv<-rb(lapply(unique(path$measure),function(g){
   f<-path[path$measure==g,];x<-f$value[f$group=="5xFAD-WT"];y<-f$value[f$group=="CD31-KD_5xFAD"]
   z<-c(x,y);dif<-mean(y)-mean(x)
   lab<-combn(seq_along(z),length(y),function(ix)mean(z[ix])-mean(z[-ix]))
   fit<-t.test(y,x)
   data.frame(measure=g,units=f$unit[1],n_ref=length(x),n_target=length(y),WT=mean(x),KD=mean(y),
    estimate=dif,change_percent=100*dif/mean(x),lo=fit$conf.int[1],hi=fit$conf.int[2],p_Welch=fit$p.value,
    p_equalvar=t.test(y,x,var.equal=TRUE)$p.value,allocations=length(lab),absolute_tail=mean(abs(lab)>=abs(dif)-1e-10))
 }))
 effv$q_Welch_BH4<-bh(effv$p_Welch,4);effv$q_label_BH4<-bh(effv$absolute_tail,4)
 wr(effv,"37_posthoc_CD31_brain_results")

 # 从导出的原始精度表生成六个分面。坐标宽高比和前期小鼠图一致。
 draw22<-function(){
   rr<-function(i)read.csv(list.files(td,sprintf("^%02d_",i),full.names=TRUE),check.names=FALSE)
   x<-rr(6);pr0<-subset(rr(8),feature=="Core");met<-rr(7)
   h<-rr(29);bkg<-rr(30);up0<-subset(rr(20),assay=="fAbeta");au<-rr(21)[1,];tm<-rr(24)
   dep0<-subset(rr(28),gene=="Nampt")
   dark<-"#142E42";teal<-"#00756F";blue<-"#285E9B";orange<-"#B44B21";purple<-"#795281"
   muted<-"#465C68";grid0<-"#DDE6E8";pale<-"#F0F5F6";white<-"white"
   par(mar=c(0,0,0,0),family="sans",xaxs="i",yaxs="i",lend=1,fg=dark)
   plot.new();plot.window(c(0,1100),c(1030,0))
   tx<-function(a,b,s,sz=14,c=dark,f=1,j=0)text(a,b,s,col=c,font=f,cex=sz/17.2,adj=c(j,.5))
   mid<-function(a,b,...){tx(a,b,...,j=.5)}
   end<-function(a,b,...){tx(a,b,...,j=1)}
   sg<-function(a,b,c,d,col=grid0,l=1,ty=1)segments(a,b,c,d,col=col,lwd=l,lty=ty)
   ln<-function(y)sg(14,y,1085,y,"#BED1D2",1.2)
   pt<-function(a,b,c,p=21,r=1.05,fill=c)points(a,b,col=c,bg=fill,pch=p,lwd=1.3,cex=r)
   hd<-function(a,b,id,s){tx(a,b,id,21,"#101E27",2);tx(a+25,b,s,17,dark,2)}
   fmt<-function(t)sub("-","−",sprintf("%+.2f",t),fixed=TRUE)
   labs<-c("5xFAD microglia","5xFAD microglia","5xFAD hippocampus","Aβ-exposed microglia")
   hd(14,22,"a","Lysosomal transcription across four mouse datasets")
   end(1085,22,"Ctsb  ·  Ctsl  ·  Lamp1  ·  Lamp2",15,teal,4)
   tx(14,48,"Each point is one library. Black bars show group means. Scores are standardized separately in each study.",14,muted)
   yy<-function(v)164-38*v
   for(j in 1:4){
     a<-173+(j-1)*257;rrr<-pr0[j,];v<-x[x$study==studies[j],]
     mid(a,75,studies[j],15,dark,2);mid(a,95,labs[j],13,muted)
     for(t in -1:1)sg(a-118,yy(t),a+118,yy(t),if(t==0)"#9AAFB6"else grid0,1,if(t==0)2 else 1)
     if(j==1)end(44,yy(-1:1),c("−1","0","1"),13,muted)
     for(k in 1:2){
       xx<-a+c(-61,61)[k];col<-c(blue,orange)[k]
       y<-v$Core[v$group==c(rrr$reference,rrr$target)[k]]
       dx<-c(0,-1,1,-2,2,-3,3)[seq_along(y)]*9
       pt(xx+dx,yy(sort(y)),col,21,.93,if(k==1)white else col)
       sg(xx-35,yy(mean(y)),xx+35,yy(mean(y)),dark,2.4)
       name<-list(c("XO4−","XO4+"),c("XO4−","XO4+"),c("Vehicle","QA"),c("WT","KD label"))[[j]][k]
       mid(xx,245,paste0(name,"  (",length(y),")"),14,col,2)
     }
     mid(a,269,paste("Δ",fmt(rrr$estimate),"SD"),15,if(j<3)teal else dark,2)
   }
   ln(290);sg(555,304,555,626)
   hd(14,315,"b","Metabolic genes and branch contrasts")
   tx(14,341,"Mean differences on the native log scale or in z-score units",13.5,muted)
   gr<-c("Nampt","Kynu","Haao","Qprt","D14","D34")
   for(i in 1:6){
     cc<-135+i*61+(i>4)*9
     mid(cc,372,gr[i],14,if(i>4)purple else dark,if(i>4)2 else 4)
     for(j in 1:4){
       y<-386+39*(j-1);if(i==1)tx(14,y+18,studies[j],14,dark,2)
       z<-met$estimate[met$study==studies[j]&met$feature==gr[i]]
       rect(cc-29,y,cc+29,y+36,col=if(!is.finite(z))"#ECF0F1" else if(z>0)"#FDF1E9"else"#EBF3FB",border=NA)
       if(is.finite(z)){
         mid(cc,y+15,fmt(z),13.6,if(z>0)orange else blue,2)
         sg(cc,y+30,cc+11*z,y+30,if(z>0)orange else blue,2.6)
       }else mid(cc,y+17,"NA",13,"#657785")
     }
   }
   tx(14,561,paste0(sum(is.finite(met$p))," of 24 positions estimable   ·   ",sum(met$q_BH<.05,na.rm=TRUE)," with BH q < 0.05"),14,teal,2)
   tx(14,587,"D14 = M1 − M4      D34 = M3 − M4      NA = unavailable",13.2,muted)
   tx(14,610,"GSE229418 uses deposited log RPKM. Other studies use log₂ CPM.",13.2,muted)
   hd(575,315,"c","How unusual is the lysosomal score?")
   tx(575,341,"5,000 matched four-gene sets per dataset",13.5,muted)
   end(1083,368,"As extreme",13,muted,2)
   dx<-function(a)851+65*a
   for(j in 1:4){
     by<-415+48*(j-1);tx(575,by-12,studies[j],14,dark,2)
     q<-bkg$delta[bkg$study==studies[j]];u<-hist(q,seq(-2.4,2.4,.06),plot=FALSE)
     v<-by-27*u$counts/max(u$counts);rect(dx(u$mids-.031),v,dx(u$mids+.031),by,col="#8FB9C1",border=NA)
     sg(dx(-2.2),by,dx(2.2),by);sg(dx(0),by-35,dx(0),by,muted,1,3)
     zz<-dx(h$observed[j]);sg(zz,by-32,zz,by,teal,2);pt(zz,by-32,teal,23,.84)
     end(1083,by-12,sprintf("%.2f%%",100*h$background_share[j]),14,teal,2)
   }
   mid(dx(-2:2),575,c("−2","−1","0","+1","+2"),13,muted)
   mid(846,607,"Δ score (SD)     ◆  Observed     |     Absolute tails, descriptive only.",13.1,muted)
   ln(638);sg(328,652,328,1008);sg(633,652,633,1008)
   hd(14,665,"d","Nampt detection")
   tx(14,692,"6-month 5xFAD cells  ·  GSE165306",13,muted)
   tx(14,723,"UMIs",13,muted,2);mid(200,723,"XO4−",13.5,blue,2);mid(280,723,"XO4+",13.5,orange,2)
   for(k in 1:4){
     y<-751+49*(k-1);v<-if(k==1)dep0$observed[1:2] else dep0$expected[2*(k-1)+c(-1,0)]
     tx(14,y,c("Raw","600","1,000","2,000")[k],14,dark,2)
     for(j in 1:2){
       cl<-c(blue,orange)[j];pt(75+v[j]*515,y+9*(j-1.5),cl,21,.89,if(j==1)white else cl)
       sg(75,y+9*(j-1.5),75+v[j]*515,y+9*(j-1.5),cl,1.5)
       mid(120+80*j,y,sprintf("%.2f%%",v[j]*100),14,cl,2)
     }
   }
   tx(14,939,"Equal-depth expectations use cells",13,muted)
   tx(14,959,"with enough UMIs. At 600 UMIs all",13,muted)
   tx(14,979,"110 negative and 458 positive cells",13,muted)
   tx(14,999,"contribute.",13,muted)
   hd(346,665,"e","Fibrillar Aβ uptake")
   tx(346,692,"Ex vivo  ·  3 mice  ·  GSE165306",13,muted)
   yy<-function(v)879-9*v
   for(t in seq(0,15,5)){end(385,yy(t),paste0(t,"%"),13,muted);sg(396,yy(t),616,yy(t))}
   for(j in 1:2){
     v<-up0$percent[up0$fraction==c("XO4-","XO4+")[j]];cl<-c(blue,orange)[j];xx<-c(450,559)[j]
     pt(xx+c(-15,0,15),yy(v),cl,21,1.1,if(j==1)white else cl)
     sg(xx-29,yy(mean(v)),xx+29,yy(mean(v)),dark,2.4);mid(xx,903,paste0(c("XO4−","XO4+")[j],"  ",sprintf("%.2f%%",mean(v))),13,cl,2)
   }
   tx(346,939,paste0("Mean gap   +",sprintf("%.2f",au$difference_pp)," percentage points"),13.1,dark,2)
   tx(346,962,"Paired P across six row matchings",13,muted)
   tx(346,987,sprintf("%.4f to %.4f",au$paired_min,au$paired_max),14,purple,2)
   hd(650,665,"f","Intracellular Aβ after washout")
   tx(650,692,"GSE331306 study  ·  Three experiments per assay",13,muted)
   for(j in 1:2){
     name<-c("Fluorescence","ELISA")[j];xx<-function(t)693+(j-1)*210+15*t
     mid(xx(4.5),723,name,14,dark,2)
     yy<-function(x)895-146*x
     for(t in c(0,.5,1)){sg(xx(0),yy(t),xx(9),yy(t));if(j==1)end(684,yy(t),paste0(t*100,"%"),12.5,muted)}
     for(k in 1:2){
       z<-tm[tm$assay==name&tm$arm==c("WT","CD31-KD")[k],]
       cl<-c(blue,orange)[k];lines(xx(z$time),yy(z$remaining),col=cl,lwd=2)
       pt(xx(z$time),yy(z$remaining),cl,if(k==1)21 else 23,.84,if(k==1)white else cl)
       tx(xx(9)+7,yy(z$remaining[4]),sprintf("%.1f%%",100*z$remaining[4]),12.8,cl,2)
     }
     mid(xx(seq(0,9,3)),913,seq(0,9,3),13,muted)
   }
   mid(873,939,"Hours after washout",13,muted)
   pt(697,965,blue,21,.85,white);tx(710,965,"WT",13.5,blue,2);pt(815,965,orange,23,.85);tx(829,965,"CD31 knockdown",13.5,orange,2)
   tx(650,994,"Group means relative to each group's value at 0 h.",13.2,muted)
 }
 show22<-function(pdf){
   nm<-fp(fig,if(pdf)"Stage2_2_Figure.pdf"else"Stage2_2_Figure.png")
   if(pdf)grDevices::cairo_pdf(nm,width=32/3,height=9.99,bg="white",family="sans")
   else grDevices::png(nm,width=3200,height=2997,res=300,bg="white",type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"))
   on.exit(dev.off());draw22()
 }
 show22(TRUE);show22(FALSE)
 writeLines(capture.output(sessionInfo()),fp(out,"sessionInfo.txt"))

status("COMPLETE");ok<-TRUE;logit("Complete: ",out); invisible(out)
}
run22()
})
