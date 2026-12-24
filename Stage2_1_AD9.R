# AD9 | Upstream analysis source. Original figure numbers are local to this step.
# AD9  Stage 2.1  |  Exploratory microglial transcriptional associations
# 在 RStudio 新会话中运行 source("E:/AD9/Stage2_1_AD9.R", encoding="UTF-8")
# 仅从 R1 冻结输入复算。默认有完整原始矩阵时进行 1,000 次逐核下采样和五折标签核查。
# AD9_ROOT / AD9_R1_RUN / AD9_R1_RDS 可指定搬迁路径。无需更改工作目录或安装新包。
local({
run21 <- function(){
  op <- options(stringsAsFactors=FALSE,digits=14,OutDec=".",scipen=0)
  on.exit(options(op),add=TRUE)
  ck <- function(ok,msg="上游数据核验未通过") if(!isTRUE(ok)) stop(msg,call.=FALSE)
  ck(getRversion()>="4.2.0","需要 R >= 4.2")
  for(p in c("Matrix","edgeR","limma")) ck(requireNamespace(p,quietly=TRUE),paste("缺少 R 包",p))
  ck(packageVersion("edgeR")>="4.2","需要 edgeR >=4.2")
  base <- Sys.getenv("AD9_ROOT","E:/AD9")
  ck(dir.exists(base),paste("项目目录不存在",base))
  base <- normalizePath(base,winslash="/",mustWork=TRUE)
  fp <- file.path
  mods <- list(Recognition=c("TREM2","CD36","MSR1","LRP1"),
               Engulfment=c("FCER1G","ITGAM","ITGB2"),
               Lysosome=c("CTSD","CTSB","CTSL","LAMP1","LAMP2"),
               Autophagy=c("TFEB","ATG5","ATG7","BECN1"),
               Maturation=c("RAB5A","RAB7A","VPS11","VPS16","VPS18","VPS33A"),
               GABARAP=c("GABARAP","ETNK1","SELENOI"))
  metabol <- c("KYNU","HAAO","QPRT","NAMPT")
  target <- c(metabol,unlist(mods,use.names=FALSE))
  ck(!anyDuplicated(target),"评分基因重叠")
  path1 <- fp(base,"14_Result1_Sun_PFC_v3.1")
  necessary <- c(fp("Local",c("PFC_donor_counts.csv","PFC_batch_fractions.csv","PFC_state_library_keys.csv","TMM_MIN20.csv")),
                 fp("Share","Tables",c("Input_manifest.csv","Panel50_definition_and_marker_overlap.csv","Panel50_filterByExpr.csv")))
  ready <- function(u) all(file.exists(fp(u,necessary)))
  u <- Sys.getenv("AD9_R1_RUN","")
  if(!nzchar(u)){
    u <- fp(path1,"20261219_173735_9708")
    if(!ready(u)){
      subd <- list.dirs(path1,recursive=FALSE); u <- subd[vapply(subd,ready,logical(1))]
      ck(length(u)==1,"请通过 AD9_R1_RUN 指定唯一完整的 R1 时间戳目录")
    }
  }
  ck(ready(u),paste("缺少 R1 输入",paste(necessary[!file.exists(fp(u,necessary))],collapse=" ")))
  cp <- Sys.getenv("AD9_R1_RDS",fp(dirname(u),"checkpoints","PFC_raw_5ef72c790751_281a4b7ad6c2.rds"))
  ck(file.exists(cp),paste("缺少 R1 计数缓存",cp))
  parent <- fp(base,"20_Stage2_1_Microglial_Function_v1.0")
  out <- fp(parent,paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
  if(dir.exists(out))out<-tempfile("run_",parent)
  share<-fp(out,"Share"); td<-fp(share,"Tables"); ld<-fp(out,"Local"); fd<-fp(share,"Figures")
  for(k in c(td,ld,fd))ck(dir.create(k,recursive=TRUE,showWarnings=FALSE),paste("无法创建",k))
  status <- function(z)writeLines(z,fp(out,"STATUS.txt"))
  status("RUNNING")
  success <- FALSE
  on.exit(if(!success)status("STOPPED - ignore incomplete output"),add=TRUE)
  logmsg<-function(...){s<-paste(format(Sys.time(),"%T"),paste0(...,collapse=""));message(s);cat(s,"\n",file=fp(out,"Run_log.txt"),append=TRUE)}
  logmsg("Stage 2.1 | ",out)
  rd<-function(f)read.csv(f,fileEncoding="UTF-8-BOM",check.names=FALSE,stringsAsFactors=FALSE)
  r1<-function(f,priv=FALSE)rd(fp(u,if(priv)"Local" else "Share/Tables",paste0(f,".csv")))
  wr<-function(z,n,where=td)write.csv(z,fp(where,paste0(n,".csv")),row.names=FALSE,na="NA",fileEncoding="UTF-8")
  catr<-function(x){r<-do.call(rbind,unname(x));rownames(r)<-NULL;r}
  mm<-r1("Input_manifest")
  frozen <- c("5ef72c7907516752793fdd93ba340b95","320739eda011f960c23367bb0d2da7be",
              "281a4b7ad6c2915916fedd37f53303da","4660a41978c6b1b3c59353820f9b8354",
              "d0adf4c788b380cda80016be6b0a3c15","c1eddd6f5bb8ceaf6c970dd6b6923c2a","91ac9a614dc4f11addb1c5d7293e5490")
  ck(identical(mm$md5,frozen),"R1 清单与冻结版本不符")
  d<-r1("PFC_donor_counts",TRUE); id<-d$subject_id; dx<-c("nonAD","earlyAD","lateAD")
  bf<-r1("PFC_batch_fractions",TRUE); keys<-r1("PFC_state_library_keys",TRUE); tmm<-r1("TMM_MIN20",TRUE)
  panel<-r1("Panel50_definition_and_marker_overlap")$gene
  fil<-r1("Panel50_filterByExpr")
  pair<-which(d$MG0>=20 & d$MG2>=20); use<-which(d$All>=20); high<-which(d$All>=50)
  gcounts<-function(i)as.numeric(table(factor(d$diagnosis[i],levels=dx)))
  ck(nrow(d)==423L && !anyDuplicated(id) && sum(d$All)==66594 && sum(d$All[use])==66102 &&
     all(gcounts(use)==c(194,122,62)) && all(gcounts(pair)==c(56,39,18)) && all(gcounts(high)==c(174,110,57)) &&
     setequal(d$sex,c("Female","Male")) && all(complete.cases(d)) && length(panel)==50 && !anyDuplicated(panel),"冻结的供体数量或分组不符")
  if(all(c("Var1","Var2","Freq")%in%names(bf))){
    ck(!anyDuplicated(bf[,c("Var1","Var2")])&&all(bf$Var1==bf$subject_id))
    B<-xtabs(Freq~Var1+Var2,bf)[id,,drop=FALSE];class(B)<-c("matrix","array")
  }else{ck(!anyDuplicated(bf$subject_id));B<-as.matrix(bf[match(id,bf$subject_id),setdiff(names(bf),"subject_id")]);rownames(B)<-id}
  B<-B[,order(colnames(B),method="radix"),drop=FALSE]
  ck(ncol(B)==15 && all(B>=0) && max(abs(rowSums(B)-1))<1e-7 && all(rowSums(B>0)==d$n_batches)&&max(abs(B*d$All-round(B*d$All)))<1e-5,"批次比例错误")
  states<-paste0("MG",c(0:8,10:12));z<-readRDS(cp)
  ck(identical(unname(z$tag$inputs),frozen)&&identical(z$tag$algorithm,"AD9_raw_aggregate_v1")&&identical(z$tag$genes,panel),"RDS 标志不符")
  raw<-z$state_counts
  ck(identical(dim(raw),c(16228L,3934L))&&is.integer(raw)&&min(raw)>=0L && !anyDuplicated(rownames(raw))&&
     identical(colnames(raw),keys$key)&&!anyDuplicated(keys$key)&&identical(paste(keys$subject_id,keys$state,sep="@"),keys$key)&&
     all(as.matrix(d[,states])==xtabs(nuclei~subject_id+state,keys)[id,states])&&all(d$All==rowSums(d[,states]))&&sum(raw)==sum(z$cell_lib),"供体和核计数不一致")
  rawgenes<-rownames(raw); measured<-intersect(c(panel,target),rawgenes)
  allY<-matrix(0L,nrow(raw),length(id),dimnames=list(rawgenes,id))
  for(k in states){
    j<-which(keys$state==k);h<-match(keys$subject_id[j],id)
    allY[,h]<-allY[,h,drop=FALSE]+raw[,j,drop=FALSE]
  }
  ck(all(rowSums(allY)==rowSums(raw)))
  pk<-c(paste0(id[pair],"@MG0"),paste0(id[pair],"@MG2"));np<-length(pair)
  Yp<-raw[,pk];Ysub<-Yp[measured,];libsP<-colSums(Yp)
  rm(z,raw);invisible(gc())
  fprint<-c(fp(u,necessary),cp)
  wr(data.frame(file=basename(fprint),md5=unname(tools::md5sum(fprint))),"00_input_md5")
  logmsg("QC OK | 423 donors, 378 eligible, 113 pairs.")
  rawfiles<-c(fp(base,"01_Stage0_Audit",mm$file[1]),fp(base,"06_Stage0_1_3_2_Final_Closure","tables",mm$file[c(3,7)]))
  doRaw<-toupper(Sys.getenv("AD9_NUCLEI","AUTO"))
  ck(doRaw%in%c("AUTO","YES","NO"),"AD9_NUCLEI should be AUTO / YES / NO")
  extra<-doRaw!="NO" && all(file.exists(rawfiles))
  if(doRaw=="YES")ck(extra,"缺少原始单核计数、映射或标志基因输入")
  reps<-1000L
  if(extra){
    logmsg("Raw checks | 1,000 balanced draws; first run may take several minutes.")
    ck(identical(unname(tools::md5sum(rawfiles)),frozen[c(1,3,7)]),"逐核输入指纹不符")
    cache<-fp(parent,"checkpoints");dir.create(cache,recursive=TRUE,showWarnings=FALSE)
    cellmap<-rd(rawfiles[2]);cellmap<-cellmap[cellmap$brain_region=="PFC" & toupper(cellmap$subject_valid)=="TRUE",]
    cellmap$state<-paste0("MG",cellmap$official_microglia_cluster)
    ck(nrow(cellmap)==66594L&&!anyDuplicated(cellmap$cell_id)&&all(xtabs(~ subject_id+state,cellmap)[id,states]==as.matrix(d[,states])))
    mk<-rd(rawfiles[3]);marker<-setdiff(intersect(unique(mk$gene),rawgenes),c(panel,target))
    sub2<-cellmap[cellmap$state%in%c("MG0","MG2"),c("subject_id","state","cell_id")]
    libkeys<-paste0(sub2$subject_id,"@",sub2$state)
    take<-which(libkeys%in%pk)
    sparsemap<-function(ind,n) Matrix::sparseMatrix(i=seq_along(ind),j=ind,x=1,dims=c(length(ind),n))
    tag<-list(algo="AD9.21.sample.1",panel=measured,marker=marker,files=frozen,order=pk,edgeR=as.character(packageVersion("edgeR")),R=as.character(getRversion()))
    cachefile<-fp(cache,"pair_mg02_v1.rds")
    readcache<-function(f)if(file.exists(f))tryCatch(readRDS(f),error=function(e)NULL) else NULL
    t<-readcache(cachefile)
    if(!identical(t$tag,tag)){
      rm(t);invisible(gc())
      logmsg("Reading frozen sparse matrix.")
      big<-readRDS(rawfiles[1])
      ck(inherits(big,"dgCMatrix")&&identical(dim(big),c(16228L,174420L))&&identical(rownames(big),rawgenes))
      m<-match(sub2$cell_id,colnames(big));ck(!anyNA(m)&&!anyDuplicated(m))
      t<-list(tag=tag,mat=big[,m,drop=FALSE])
      rm(big);invisible(gc());saveRDS(t,cachefile,compress=FALSE)
    }
    Z<-t$mat;rm(t)
    ck(identical(colnames(Z),sub2$cell_id)&&identical(rownames(Z),rawgenes))
    Zp<-Z[,take];jg<-match(libkeys[take],pk);nx<-length(pk)
    ck(all(as.matrix(Zp%*%sparsemap(jg,nx))==Yp),"逐核计数与聚合不符")
    inds<-split(seq_along(jg),factor(jg,levels=seq_len(nx)))
    ck(length(inds)==226L&&min(lengths(inds))>=20L)
    A<-sparsemap(rep(seq_len(nx),each=20),nx)
    RNGkind("Mersenne-Twister","Inversion","Rejection")
    drawone<-function(k){
      set.seed(20261220L+k)
      ix<-unlist(lapply(inds,function(v)v[sample.int(length(v),20L,replace=FALSE)]),use.names=FALSE)
      v<-as.matrix(Zp[,ix,drop=FALSE]%*%A)
      eff<-colSums(v)*edgeR::calcNormFactors(v,method="TMM")
      dat<-v[measured,,drop=FALSE]
      list(eff=unname(eff),counts=unname(dat))
    }
    chunks<-split(seq_len(reps),ceiling(seq_len(reps)/25))
    for(i in seq_along(chunks)){
      f<-fp(cache,sprintf("samples_%03d.rds",i)); cc<-readcache(f)
      if(!identical(cc$tag,tag)||!identical(cc$ix,chunks[[i]])||length(cc$y)!=length(chunks[[i]])){
        cc<-list(tag=tag,ix=chunks[[i]],y=lapply(chunks[[i]],drawone))
        saveRDS(cc,f,compress=FALSE)
        logmsg("Balanced draws ",max(cc$ix),"/",reps)
      }
    }
    rm(Zp,cc);invisible(gc())
  } else logmsg("Raw checks skipped: ",if(doRaw=="NO")"AD9_NUCLEI=NO" else paste(basename(rawfiles[!file.exists(rawfiles)]),collapse=" "))
  # 统一计分与过滤。配对库共同计算 TMM，按状态分别筛选。
  normalize <- function(Y){
    lib <- colSums(Y); nf <- edgeR::calcNormFactors(Y,method="TMM")
    j<-match(colnames(Y),tmm$library)
    ck(!anyNA(j)&&all(lib==tmm$total[j])&&max(abs(nf-tmm$factor[j]))<1e-6,"与 R1 TMM 不一致")
    as.numeric(lib*nf)
  }
  lc <- function(Y,eff,prior=2){
    ans<-t(edgeR::cpm(Y,lib.size=eff,log=TRUE,prior.count=prior))
    colnames(ans)<-measured;ans
  }
  eligible<-function(Y,eff,g,scope,verify=TRUE){
    keep<-edgeR::filterByExpr(Y,lib.size=eff,group=g,min.count=10,min.total.count=15,large.n=10,min.prop=.7)
    names(keep)<-rownames(Y)
    if(verify){
      f<-fil[fil$min_nuclei==20&fil$scope==scope,]
      ck(identical(f$gene,panel)&&identical(unname(keep[panel]),f$pass),paste("筛选失败",scope))
    }
    n0<-min(table(g));nr<-ceiling(if(n0>10)10+.7*(n0-10) else n0)
    threshold<-1e7/median(eff)
    genes<-unique(c(panel,target));yy<-Y[measured,,drop=FALSE]
    hits<-rowSums(sweep(yy,2,eff,"/")*1e6>=threshold)
    data.frame(scope=scope,gene=genes,n=ncol(Y),present=genes%in%measured,
      nonzero=unname(rowSums(yy>0)[genes]),CPM_cut=threshold,n_at_cut=unname(hits[genes]),
      required=nr,pass=unname(keep[genes]),row.names=NULL)
  }
  i0<-seq_len(np);i2<-i0+np
  Ua<-allY[,use]; ea<-normalize(Ua); ep<-normalize(Yp)
  fa<-eligible(Ua,ea,d$diagnosis[use],"All")
  f0<-eligible(Yp[,i0],ep[i0],d$diagnosis[pair],"Paired_MG0")
  f2<-eligible(Yp[,i2],ep[i2],d$diagnosis[pair],"Paired_MG2")
  wr(rbind(fa,f0,f2),"01_gene_eligibility")
  getpass<-function(f)f$gene[which(f$pass)]
  pa<-getpass(fa); pp<-intersect(getpass(f0),getpass(f2)); both<-intersect(panel,pp)
  fg<-c("NAMPT","KYNU")
  ck(length(both)==18L && all(metabol%in%pa) && setequal(intersect(pp,metabol),fg),"主预测基因资格与 R1 不符")
  la<-lc(Ua[measured,],ea);lp<-lc(Ysub,ep)
  subdiff<-function(x){v<-x[i2,,drop=FALSE]-x[i0,,drop=FALSE];rownames(v)<-id[pair];v}
  fmt<-function(x)paste(x,collapse=" ")
  design<-function(ind){
    h<-d[ind,]; b<-B[ind,,drop=FALSE];b<-b[,colSums(b)>0,drop=FALSE]
    ref<-which.max(colSums(b))
    x<-cbind(Intercept=1,earlyAD=1*(h$diagnosis=="earlyAD"),lateAD=1*(h$diagnosis=="lateAD"),
      age10=(h$age-85)/10,Male=1*(h$sex=="Male"),PMI=h$pmi,b[,-ref,drop=FALSE])
    ck(qr(x)$rank==ncol(x),"协变量秩不足")
    x
  }
  C0<-list(All=design(use),Paired=design(pair))
  C<-list(All=cbind(C0$All,N=log2(d$All[use]),eff=log2(ea)),
          Paired=cbind(C0$Paired,N0=log2(d$MG0[pair]),N2=log2(d$MG2[pair]),eff0=log2(ep[i0]),eff2=log2(ep[i2])))
  # 对每个单独的主模型和每个灵敏度模型检查秩、杠杆及可估性，保留无法估计的计划位置。
  fit<-function(X,y,terms){
    N<-nrow(X); a<-data.frame(term=terms,n=N,k=ncol(X),df=N-ncol(X),max_h=NA_real_,
          beta=NA_real_,se=NA_real_,low=NA_real_,high=NA_real_,p=NA_real_,
          loo_min=NA_real_,loo_max=NA_real_,same_sign=NA_integer_,reason="OK")
    fail<-function(z){a$reason<-z;a}
    if(!all(is.finite(y)))return(fail("module below gate"))
    if(!all(is.finite(X)))return(fail("predictor unavailable"))
    if(sd(y)<1e-10)return(fail("constant outcome"))
    m<-lm.fit(X,y)
    if(m$rank<ncol(X)||N<=ncol(X))return(fail("rank loss"))
    V<-tryCatch(solve(crossprod(X),t(X)),error=function(e)NULL)
    if(is.null(V))return(fail("singular design"))
    h<-colSums(t(X)*V);a$max_h<-max(h)
    if(max(h)>=1-1e-7)return(fail("leverage 1"))
    imp<-sweep(V[terms,,drop=FALSE],2,m$residuals/(1-h),"*")
    se<-sqrt(rowSums(imp^2))
    if(any(!is.finite(se)|se<1e-12))return(fail("unstable standard error"))
    a$beta<-unname(m$coefficients[terms]);a$se<-unname(se)
    a$low<-a$beta-qt(.975,a$df)*se;a$high<-a$beta+qt(.975,a$df)*se
    a$p<-2*pt(-abs(a$beta/se),a$df)
    omit<-a$beta-imp
    a$loo_min<-apply(omit,1,min);a$loo_max<-apply(omit,1,max)
    a$same_sign<-rowSums(sign(omit)==sign(a$beta));a
  }
  bh<-function(a,n=nrow(a)){
    ck(nrow(a)==n);a$planned<-n;a$estimated<-sum(is.finite(a$p));a$q_BH<-p.adjust(a$p,"BH",n=n);a
  }
  settings<-names(C);idset<-list(All=use,Paired=pair)
  normref<-function(L,ix){
    mu<-colMeans(L[ix,,drop=FALSE]);s<-apply(L[ix,,drop=FALSE],2,sd)
    s[!is.finite(s)|s<1e-10]<-NA_real_
    list(mu=mu,sd=s)
  }
  zn<-function(L,r)sweep(sweep(L,2,r$mu,"-"),2,r$sd,"/")
  refix<-function(k)which(d$diagnosis[idset[[k]]]=="nonAD")
  refine<-function(x,ix)(x-mean(x[ix]))/sd(x[ix])
  scores<-function(k,L,genes=NULL,ref=NULL){
    ix<-refix(k); ok<-if(k=="All")pa else pp
    if(is.null(ref))ref<-normref(L,ix)
    gz<-zn(L,ref)
    if(is.null(genes))genes<-lapply(mods,function(mm){
      keep<-intersect(mm,ok);keep<-keep[is.finite(ref$sd[keep])]
      if(length(keep)>=max(2,ceiling(length(mm)/2)))keep else character()
    })
    P<-vapply(genes,function(gs){
      if(!length(gs))return(rep(NA_real_,nrow(L)))
      v<-rowMeans(gz[,gs,drop=FALSE])
      if(!is.finite(sd(v[ix]))||sd(v[ix])<1e-10)return(rep(NA_real_,nrow(L)))
      refine(v,ix)
    },numeric(nrow(L)))
    if(k=="All"){
      V<-cbind(M3=refine(rowMeans(gz[,c("KYNU","HAAO")]),ix),M4=gz[,"QPRT"],M1=gz[,"NAMPT"])
      x<-cbind(D34=V[,"M3"]-V[,"M4"],D14=V[,"M1"]-V[,"M4"])
      y<-P
    }else{
      V<-NULL;x<-subdiff(L[,fg]);y<-subdiff(P)
    }
    list(x=x,y=y,V=V,members=genes,ref=ref,proxy=P)
  }
  S<-list(All=scores("All",la),Paired=scores("Paired",lp))
  registry<-catr(lapply(settings,function(k)catr(lapply(names(mods),function(j){
    g<-mods[[j]];s<-S[[k]]; ok<-if(k=="All")pa else pp
    e<-intersect(g,ok)
    data.frame(setting=k,module=j,definition=fmt(g),unmeasured=fmt(setdiff(g,measured)),
        failed=fmt(setdiff(intersect(g,measured),ok)),pass=fmt(e),required=max(2,ceiling(length(g)/2)),
        scored=fmt(s$members[[j]]),usable=all(is.finite(s$y[,j])))
  }))))
  wr(registry,"02_module_gate")
  for(k in settings){
    s<-S[[k]];ii<-idset[[k]]
    wr(data.frame(subject_id=id[ii],diagnosis=d$diagnosis[ii],s$x,s$y,C[[k]],check.names=FALSE),paste0("model_",k),ld)
    wr(data.frame(gene=measured,mean=s$ref$mu,sd=s$ref$sd),paste0("reference_",k),ld)
  }
  delta<-subdiff(lp)
  wr(data.frame(subject_id=id[pair],diagnosis=d$diagnosis[pair],delta),"paired_log2CPM_difference",ld)
  anchor<-catr(lapply(settings,function(k)catr(lapply(colnames(S[[k]]$x),function(g)
    data.frame(setting=k,predictor=g,fit(C0[[k]],S[[k]]$x[,g],dx[3:2]))))))
  print(anchor[,c("predictor","term","beta")])
  wr(anchor,"03_R2_R3_coefficient_check")
  ck(max(abs(anchor$beta[anchor$term=="lateAD"]-c(-.2116862,-.0325506,-.310304,-.058075)))<2e-5,"R2/R3 诊断系数不符")
  logmsg("R2/R3 checked. Starting association models.")
  assoc<-function(k,s=S[[k]],cov=C[[k]],ix=seq_len(nrow(s$x)),mode="slope",only=names(mods)){
    X<-cov[ix,,drop=FALSE]
    predictors<-switch(mode,diagnosis="diagnosis",components="joint",colnames(s$x))
    catr(lapply(predictors,function(pr){
      Zm<-X; terms<-dx[2:3]
      if(mode=="components"){Zm<-cbind(X,s$V[ix,,drop=FALSE]);terms<-colnames(s$V)}
      if(mode%in%c("slope","interaction")){
        v<-s$x[ix,pr];Zm<-cbind(X,exposure=v);terms<-"exposure"
        if(mode=="interaction"){Zm<-cbind(Zm,xEarly=v*X[,"earlyAD"],xLate=v*X[,"lateAD"]);terms<-c("xEarly","xLate")}
      }
      catr(lapply(only,function(j)data.frame(setting=k,predictor=pr,module=j,fit(Zm,s$y[ix,j],terms))))
    }))
  }
  main<-bh(catr(lapply(settings,assoc)),24)
  int<-bh(catr(lapply(settings,assoc,mode="interaction")),48)
  dz<-bh(catr(lapply(settings,assoc,mode="diagnosis")),24)
  wr(main,"04_primary_BH24");wr(int,"05_interactions_BH48");wr(dz,"06_proxy_diagnosis_BH24")
  wr(bh(assoc("All",mode="components"),18),"07_joint_components_BH18")
  signrows<-function(v){
    pos<-sum(v>0);neg<-sum(v<0)
    data.frame(n=length(v),positive=pos,negative=neg,ties=length(v)-pos-neg,
     median=median(v),Q1=unname(quantile(v,.25)),Q3=unname(quantile(v,.75)),
     p=if(pos+neg)binom.test(pos,pos+neg,p=.5,alternative="two.sided")$p.value else NA_real_)
  }
  sig<-bh(catr(lapply(both,function(g)data.frame(gene=g,signrows(delta[,g])))),18)
  ck(all(sig$positive[match(c(fg,"APOE"),sig$gene)]==c(96,43,104)))
  wr(sig,"08_panel_paired_sign_BH18")
  wr(catr(lapply(c("All",dx),function(a)catr(lapply(both,function(g){
    ii<-which(a=="All"|d$diagnosis[pair]==a)
    data.frame(stratum=a,gene=g,signrows(delta[ii,g])[,1:7])
  })))),"09_state_descriptive")
  print(registry[,c("setting","module","scored")]);print(main[,c("predictor","module","beta","q_BH")])
  # 预定敏感性。固定样本与参考参数的删一供体精确 OLS 影响值见主表 loo_*。
  sens<-list()
  for(k in settings) {
    s<-S[[k]];ix<-idset[[k]]
    sens[[length(sens)+1L]]<-data.frame(check="omit_yield_depth",assoc(k,cov=C0[[k]]))
    for(a in c(.5,5)){
      L<-if(k=="All")lc(Ua[measured,],ea,a) else lc(Ysub,ep,a)
      sens[[length(sens)+1L]]<-data.frame(check=paste0("prior_",a),assoc(k,scores(k,L,s$members)))
    }
    for(j in names(mods)){
      if(length(s$members[[j]])<3L)next
      for(g in s$members[[j]]){
        m<-s$members;m[[j]]<-setdiff(m[[j]],g)
        sm<-scores(k,if(k=="All")la else lp,m)
        sens[[length(sens)+1L]]<-data.frame(check=paste0("omit_",g),assoc(k,sm,only=j))
      }
    }
  }
  frac<-as.matrix(d[use,states])/d$All[use]
  sens<-c(sens,list(
    data.frame(check="all_state_shares",assoc("All",cov=cbind(C$All,frac[,-1]))),
    data.frame(check="MG0_MG2_shares",assoc("All",cov=cbind(C$All,frac[,c("MG0","MG2")]))),
    data.frame(check="MIN50_frozen",assoc("All",ix=match(high,use))),
    data.frame(check="paired_subset_pooled",assoc("All",cov=C$All[,colSums(abs(C$All[match(pair,use),,drop=FALSE]))>0,drop=FALSE],ix=match(pair,use))),
    data.frame(check="MG2_within_pair_share",assoc("Paired",cov=cbind(C$Paired,
                 prop=d$MG2[pair]/(d$MG0[pair]+d$MG2[pair]))))))
  seT<-catr(sens);wr(seT,"10_sensitivity_descriptive")
  # 标准化差值为入选减未入选，以两组方差均值开方为分母。比例也用此定义。
  select<-use%in%pair
  features<-cbind(age=d$age[use],male=as.numeric(d$sex[use]=="Male"),pmi=d$pmi[use],nuclei=d$All[use],
    eff=ea,log2nuclei=log2(d$All[use]),log2eff=log2(ea),n_batches=d$n_batches[use],B[use,])
  smd<-catr(lapply(c("All",dx),function(x)catr(lapply(colnames(features),function(fe){
    incl<-x=="All"|d$diagnosis[use]==x
    a<-features[incl&select,fe];b<-features[incl&!select,fe];den<-sqrt((var(a)+var(b))/2)
    lo<-max(min(a),min(b));hi<-min(max(a),max(b))
    data.frame(stratum=x,variable=fe,n_in=length(a),n_out=length(b),mean_in=mean(a),mean_out=mean(b),
       sd_in=sd(a),sd_out=sd(b),SMD=if(den>0)(mean(a)-mean(b))/den else NA_real_,
       nonzero_in=sum(a>0),nonzero_out=sum(b>0),common_min=lo,common_max=hi,
       n_in_inside=sum(a>=lo&a<=hi),n_out_inside=sum(b>=lo&b<=hi))
  }))))
  wr(smd,"11_paired_selection")
  wr(catr(lapply(c("All",dx),function(x){
    ii<-x=="All"|d$diagnosis[use]==x
    data.frame(stratum=x,as.data.frame(as.table(cor(cbind(S$All$V,S$All$x)[ii,])),responseName="Pearson_r"))
  })),"12_branch_dependence")
  # 供体水平完整模型定义。门槛失败不替换，配对 I34 / I14 不能用 ΔNAMPT、ΔKYNU 填补。
  wr(data.frame(setting=rep(settings,each=3),diagnosis=rep(dx,2),n=c(gcounts(use),gcounts(pair)),
       reference=c(rep("nonAD pooled",3),rep("nonAD MG0",3))),"13_denominators")
  wr(catr(lapply(settings,function(k)data.frame(setting=k,covariate=colnames(C[[k]]),
       omitted_batch=colnames(B)[which.max(colSums(B[idset[[k]],,drop=FALSE]))]))),"14_adjustment")
  # 事后阴性对照诊断（不纳入主检验）：背景基因按丰度、非零比例、logCPM 标准差配近邻。
  # 检查相似表达/稀疏度的随机分子差值能否普遍产生同样的偏相关，不把尾部频率当作显著性。
  bg<-setdiff(rawgenes[edgeR::filterByExpr(Ua,group=d$diagnosis[use],lib.size=ea)],c(panel,target))
  ck(length(bg)>=200)
  cand<-unique(c(bg,"NAMPT","QPRT"))
  Lb<-t(edgeR::cpm(Ua[cand,],lib.size=ea,log=TRUE,prior.count=2))
  av<-cbind(mean=colMeans(Lb),detected=rowMeans(Ua[cand,]>0),spread=apply(Lb,2,sd))
  avs<-scale(av)
  near<-lapply(c("NAMPT","QPRT"),function(j){
    ds<-rowSums(sweep(avs[bg,],2,avs[j,],"-")^2)
    bg[order(ds,seq_along(ds))[1:100]]
  })
  wr(catr(lapply(1:2,function(j){
    ff<-c("NAMPT","QPRT")[j];ii<-c(ff,near[[j]])
    data.frame(index=ff,gene=ii,dist=sqrt(rowSums(sweep(avs[ii,],2,avs[ff,],"-")^2)),av[ii,])
  })),"15_background_neighbors")
  idx<-expand.grid(plus=near[[1]],minus=near[[2]],stringsAsFactors=FALSE)
  idx<-idx[idx$plus!=idx$minus,,drop=FALSE]
  Lb<-zn(Lb,normref(Lb,refix("All")))
  qrC<-qr(C$All)
  xr<-qr.resid(qrC,Lb[,idx$plus]-Lb[,idx$minus])
  yr<-qr.resid(qrC,S$All$y)
  bgcor<-cor(xr,yr); obs<-drop(cor(qr.resid(qrC,S$All$x[,"D14"]),yr))
  wr(data.frame(module=names(mods),partial_r=obs,n_background=nrow(idx),
    median_r=apply(bgcor,2,median),abs_95=apply(abs(bgcor),2,quantile,.95),
    share_at_least_as_extreme=colMeans(sweep(abs(bgcor),2,abs(obs),">="))),"16_posthoc_background")
  # 进一步核查两个分支在调整模型中的独立系数以及跨诊断组方向，均为事后描述。
  wr(catr(lapply(dx,function(a){
    ix<-which(d$diagnosis[use]==a);cv<-C$All[ix,-(2:3)]
    cv<-cv[,colSums(abs(cv))>0,drop=FALSE]
    catr(lapply(names(mods),function(j)
       data.frame(group=a,module=j,fit(cbind(cv,exposure=S$All$x[ix,"D14"]),S$All$y[ix,j],"exposure"))))
  })),"17_posthoc_D14_by_group")
  rm(Lb,xr,bgcor);invisible(gc())
  wr(bh(assoc("All",cov=cbind(C$All,frac[,-1]),mode="components"),18),"18_posthoc_components_with_composition")
  wr(assoc("All",cov=cbind(C$All,frac[,-1]),mode="interaction"),"19_posthoc_interaction_with_composition")
  # 对同一批 378 位供体统一核查组成调整前后各基因的斜率，描述性。
  wr(catr(lapply(c(FALSE,TRUE),function(comp){
     x<-if(comp)cbind(C$All,frac[,-1]) else C$All
     catr(lapply(names(mods),function(j)catr(lapply(S$All$members[[j]],function(g){
       data.frame(composition=comp,module=j,gene=g,
          fit(cbind(x,exposure=S$All$x[,"D14"]),zn(la,S$All$ref)[,g],"exposure"))
     }))))
  })),"20_posthoc_gene_decomposition")
  logmsg("Sensitivity and selection checks written.")
  if(extra){
    # 标签检查只处理原标签属于 MG0 / MG2 的核，绝不把其他状态或 C01 强行归类。
    # 训练期每位供体同一折；先验标记表来自原研究，因此是内部一致性诊断。
    logmsg("Five-fold donor-held-out MG0 vs MG2 mapping.")
    classes<-c("MG0","MG2")
    genesO<-intersect(marker,unique(mk$gene[mk$microgliaState%in%classes]))
    ck(length(genesO)>10&&!any(genesO%in%c(panel,target)))
    libO<-Matrix::colSums(Z)-Matrix::colSums(Z[measured,])
    ck(min(libO)>0)
    W<-log1p(sweep(as.matrix(Z[genesO,]),2,libO/1e4,"/"))
    set.seed(20261220L)
    fold<-integer(length(id))
    for(a in dx){ix<-which(d$diagnosis==a);fold[ix]<-sample(rep(1:5,length.out=length(ix)))}
    nf<-fold[match(sub2$subject_id,id)];obsO<-sub2$state
    pred<-rep(NA_character_,ncol(W))
    for(f in 1:5){
      train<-which(nf!=f); test<-which(nf==f)
      ck(!length(intersect(sub2$subject_id[train],sub2$subject_id[test])))
      centers<-vapply(classes,function(g)rowMeans(W[,train[obsO[train]==g],drop=FALSE]),numeric(nrow(W)))
      # 欧氏最近质心判别；平局采用固定的第一类
      margin<-as.numeric(crossprod(centers[,2]-centers[,1],W[,test,drop=FALSE]))-
               .5*sum(centers[,2]^2-centers[,1]^2)
      pred[test]<-classes[1L+(margin>0)]
    }
    ck(!anyNA(pred))
    wr(data.frame(gene=genesO),"21_oof_features")
    wr(catr(lapply(0:5,function(f)catr(lapply(classes,function(g){
      ii<-nf==f|f==0; a<-sum(ii&obsO==g);b<-sum(ii&pred==g);h<-sum(ii&pred==g&obsO==g)
      data.frame(fold=if(f==0)"all" else as.character(f),state=g,original=a,predicted=b,correct=h,recall=h/a,precision=h/b)
    })))),"22_oof_accuracy")
    tabO<-table(factor(sub2$subject_id,levels=id),factor(pred,levels=classes))
    okO<-which(rowSums(tabO>=20)==2); keepO<-intersect(pair,okO);nk<-length(keepO)
    wr(data.frame(diagnosis=dx,orig=gcounts(pair),oof=gcounts(okO),kept=gcounts(keepO),
       lost=gcounts(setdiff(pair,okO)),gained=gcounts(setdiff(okO,pair))),"23_oof_selection")
    wr(data.frame(subject_id=id,fold=fold,original_0=d$MG0,original_2=d$MG2,pred_0=tabO[,1],pred_2=tabO[,2]),"predictions_by_donor",ld)
    if(nk>=2L && all(gcounts(keepO)>0L)){
      ko<-c(paste0(id[keepO],"@MG0"),paste0(id[keepO],"@MG2"))
      mapO<-match(paste0(sub2$subject_id,"@",pred),ko);uu<-which(!is.na(mapO))
      Yo<-as.matrix(Z[,uu]%*%sparsemap(mapO[uu],2*nk));colnames(Yo)<-ko
      ck(all(colSums(Yo)>0)&&all(Yo[,seq_len(nk),drop=FALSE]+Yo[,nk+seq_len(nk),drop=FALSE]==
          Yp[,match(keepO,pair),drop=FALSE]+Yp[,np+match(keepO,pair),drop=FALSE]))
      elO<-colSums(Yo)*edgeR::calcNormFactors(Yo,method="TMM")
      fgO<-lapply(1:2,function(s){
        ii<-seq_len(nk)+(s-1)*nk
        eligible(Yo[,ii],elO[ii],d$diagnosis[keepO],classes[s],FALSE)
      })
      wr(catr(fgO),"24_oof_gene_gate")
      Lo<-lc(Yo[measured,],elO)
      relabel<-Lo[seq_len(nk)+nk,,drop=FALSE]-Lo[seq_len(nk),,drop=FALSE]
      zold<-match(keepO,pair)
      # 为拆开 TMM 参照群体变化，在共同供体上再归一化原始标签。
      Yc<-Yp[,c(zold,zold+np)]
      Lc<-lc(Yc[measured,],colSums(Yc)*edgeR::calcNormFactors(Yc,method="TMM"))
      orig_common<-Lc[seq_len(nk)+nk,,drop=FALSE]-Lc[seq_len(nk),,drop=FALSE]
      wr(catr(lapply(fg,function(g){
        a<-delta[zold,g];b<-relabel[,g];o<-orig_common[,g]
        data.frame(gene=g,n=nk,passed_remap=all(vapply(fgO,function(ff)g%in%getpass(ff),logical(1))),
          published_frozen_median=median(a),published_common_median=median(o),remap_median=median(b),
          published_positive=sum(o>0),remap_positive=sum(b>0),remap_negative=sum(b<0),ties=sum(b==0),
          same_sign=sum(sign(o)==sign(b)),spearman=cor(o,b,method="spearman"))
      })),"25_oof_state_check")
      rm(Yo,Yc)
    }else logmsg("Insufficient overlap after remapping. No remapped effects estimated.")
    rm(Z,W);invisible(gc())
    # 1,000 次不放回抽样。基因及 MG0 的标准化参照固定；不累加重复抽样的样本量。
    # 每次 TMM、prior.count 引入的库偏移按本轮全部 226 库重算。
    logmsg("Scoring 1,000 balanced draws.")
    good<-which(registry$usable[registry$setting=="Paired"])
    activeP<-names(mods)[good]
    iref<-refix("Paired"); rr<-S$Paired$ref
    scaleP<-vapply(S$Paired$members[good],function(gs)
      sd(rowMeans(zn(lp,rr)[iref,gs,drop=FALSE])),numeric(1))
    drawscore<-function(v,b){
      ck(length(v$eff)==2*np && all(v$eff>0) && all(dim(v$counts)==c(length(measured),2*np)))
      L<-lc(v$counts,v$eff); dl<-subdiff(L)
      gz<-zn(L,rr)
      Y<-subdiff(vapply(S$Paired$members[good],function(gs)
        rowMeans(gz[,gs,drop=FALSE]),numeric(2*np)))
      Y<-sweep(Y,2,scaleP,"/")
      Z1<-C0$Paired;Z2<-cbind(Z1,eff0=log2(v$eff[i0]),eff2=log2(v$eff[i2]))
      dis<-lm.fit(Z1,dl[,fg])$coefficients
      mat<-t(v$counts);colnames(mat)<-measured
      a<-matrix(NA_real_,2,length(mods),dimnames=list(fg,paste0("slope_",names(mods))))
      for(g in fg){
        r<-lm.fit(cbind(Z2,exposure=dl[,g]),Y)
        if(r$rank==ncol(Z2)+1L)a[g,good]<-r$coefficients["exposure",]
      }
      data.frame(replicate=b,gene=fg,pos=colSums(dl[,fg]>0),neg=colSums(dl[,fg]<0),tie=colSums(dl[,fg]==0),
            median=apply(dl[,fg],2,median),zero0=colSums(mat[i0,fg]==0),zero2=colSums(mat[i2,fg]==0),
            earlyAD=dis["earlyAD",],lateAD=dis["lateAD",],a,row.names=NULL)
    }
    dr<-vector("list",reps)
    for(i in seq_along(chunks)){
      cc<-readRDS(fp(cache,sprintf("samples_%03d.rds",i)))
      ck(identical(cc$tag,tag)&&identical(cc$ix,chunks[[i]]))
      for(j in seq_along(cc$ix)){b<-cc$ix[j];dr[[b]]<-drawscore(cc$y[[j]],b)}
    }
    draws<-catr(dr)
    ck(nrow(draws)==2000&&all(draws$pos+draws$neg+draws$tie==113))
    wr(draws,"26_equal_nuclei_draws")
    qdraw<-catr(lapply(fg,function(g)catr(lapply(setdiff(names(draws),c("replicate","gene")),function(key){
      x<-draws[draws$gene==g,key];x<-x[is.finite(x)]
      q<-if(length(x))quantile(x,c(.025,.5,.975),names=FALSE) else rep(NA_real_,3)
      data.frame(gene=g,metric=key,valid=length(x),not_estimated=reps-length(x),
        pct025=q[1],median=q[2],pct975=q[3],fraction_gt_zero=if(length(x))mean(x>0) else NA_real_)
    }))))
    wr(qdraw,"27_equal_nuclei_summary")
    logmsg("Raw checks complete.")
  }
  # 见到主结果后才追加的诊断特异性检查。所有三个组分及两组交互项同时进入。
  # 保留 3 x 2 x 6 的全家族，绝不替代原分支交互族。
  postV<-S$All$V
  eV<-postV*C$All[,"earlyAD"];lV<-postV*C$All[,"lateAD"]
  colnames(eV)<-paste0("earlyAD_",colnames(postV));colnames(lV)<-paste0("lateAD_",colnames(postV))
  jointX<-cbind(C$All,frac[,-1],postV,eV,lV)
  jointI<-bh(catr(lapply(names(mods),function(j)
    data.frame(module=j,fit(jointX,S$All$y[,j],c(colnames(eV),colnames(lV)))))),36)
  wr(jointI,"29_posthoc_components_interactions_BH36")
  # 事后检查 NAMPT 组分在各种条件下的稳定性，单独标注，不能置换主模型。
  cpgrid<-list()
  for(keep in c("full",S$All$members$Lysosome)){
    g<-S$All$members
    if(keep!="full")g$Lysosome<-setdiff(g$Lysosome,keep)
    if(length(g$Lysosome)<2)next
    for(ad in c(FALSE,TRUE)){
      sv<-scores("All",la,g)
      model<-if(ad)cbind(C$All,frac[,-1]) else C$All
      cpgrid[[length(cpgrid)+1L]]<-data.frame(composition=ad,omit=keep,
             assoc("All",sv,cov=model,mode="components",only="Lysosome"))
    }
  }
  ccgrid<-catr(cpgrid);wr(ccgrid,"28_posthoc_lysosome_components")
  # 供体转录评分图。数字和点均来自汇总表，方块为模型可估状态，不绘制模拟数据。
  plot_overview<-function(){
    par(mar=rep(0,4),family="sans",xaxs="i",yaxs="i")
    plot.new();plot.window(xlim=c(0,1000),ylim=c(938,0))
    ink<-"#152F41";gray<-"#496270";teal<-"#007970";blue<-"#296198";vio<-"#795488"
    rust<-"#B95224";rule<-"#C8D6D9";lite<-"#F2F6F7"
    tx<-function(x,y,l,s=10,col=ink,b=FALSE,a=0)text(x,y,l,cex=s/14,col=col,font=if(b)2 else 1,adj=c(a,.5))
    ln<-function(x,y,X,Y,col=rule,w=.8,lt=1)segments(x,y,X,Y,col=col,lwd=w,lty=lt)
    title<-function(x,y,letter,t){tx(x,y,letter,17,ink,TRUE);tx(x+26,y,t,13,ink,TRUE)}
    val<-function(x)ifelse(is.na(x),"NA",formatC(x,digits=3,format="f"))
    title(16,22,"a","Metabolic scores and phagolysosomal transcripts")
    tx(984,22,"Human prefrontal microglia",11,gray,FALSE,1)
    tx(16,51,"Adjusted slopes and BH q values across 24 planned tests. Each donor contributes once per model.",10,gray)
    for(x in c(381,790))ln(x-187,95,x+187,95)
    tx(381,80,"All states    /    378 donors",11,blue,TRUE,.5)
    tx(790,80,"MG2 minus MG0    /    113 donors",11,rust,TRUE,.5)
    tx(16,113,"Transcript set",10,gray,TRUE)
    for(i in 1:4){
      xx<-c(285,477,694,886)[i]; g<-c("D34","D14",fg)[i]
      tx(xx,113,c("D34","D14","Change in NAMPT","Change in KYNU")[i],10,ink,TRUE,.5)
      for(j in 1:6){
        a<-main[main$predictor==g&main$module==names(mods)[j],]; yy<-148+(j-1)*39
        sig0<-is.finite(a$q_BH)&&a$q_BH<.05
        if(i==1)tx(16,yy,c("Recognition","Engulfment","Lysosome","Autophagy","Maturation","ETNK1 / SELENOI")[j],10,ink,TRUE)
        rect(xx-94,yy-18,xx+94,yy+18,col=if(sig0)"#DBF1EB" else if(is.na(a$beta))"#E7EAED" else lite,border=NA)
        if(is.na(a$beta))tx(xx,yy,"Not eligible",9,gray,FALSE,.5) else{
          tx(xx-7,yy,sprintf("%+.3f",a$beta),10,if(sig0)teal else ink,TRUE,1)
          tx(xx+3,yy,paste("q",val(a$q_BH)),9,if(sig0)teal else gray,sig0)
        }
      }
    }
    tx(16,381,"Slopes use different units across settings. No diagnosis interaction passed BH correction.",10,gray)
    ln(16,404,984,404)
    title(16,430,"b","D14 and lysosomal transcripts")
    title(533,430,"c","Lysosomal score by omitted gene")
    ln(514,425,514,721)
    tx(16,460,"D14 = standardized NAMPT minus standardized QPRT",9.6,gray)
    tx(533,460,"D14 association in the 378-donor model",9.6,gray)
    for(i in 1:2){
      x0<-if(i==1)197 else 688;trans<-function(x)x0+((x+.16)/.5)*227
      for(v in c(-.1,0,.1,.2,.3)){
        ln(trans(v),496,trans(v),672,if(v==0)gray else rule,.7,if(v==0)2 else 1)
        tx(trans(v),690,format(v,trim=TRUE),9,gray,FALSE,.5)
      }
      for(j in 1:5){
        u<-c("Base","MG0 + MG2 shares","All state shares","MIN50","Paired subset")[j]
        om<-c("Full set","CTSB","CTSL","LAMP1","LAMP2")[j]
        z<-if(j==1)main[main$predictor=="D14"&main$module=="Lysosome",] else{
          mark<-if(i==1)c("","MG0_MG2_shares","all_state_shares","MIN50_frozen","paired_subset_pooled")[j] else paste0("omit_",om)
          seT[seT$check==mark & seT$predictor=="D14" & seT$module=="Lysosome",]
        }
        yy<-512+(j-1)*37;clr<-if(j==1)teal else if(i==1)blue else vio
        tx(if(i==1)16 else 533,yy,if(i==1)u else om,10,ink,j==1)
        ln(trans(z$low),yy,trans(z$high),yy,clr,1.6)
        points(trans(z$beta),yy,pch=21,bg=clr,col="white",lwd=.6,cex=1.15)
        tx(if(i==1)491 else 980,yy,val(z$beta),10,clr,TRUE,1)
      }
    }
    tx(500,722,"Lysosome score per D14 unit   /   pointwise 95% CI with HC3 standard errors",9.5,gray,FALSE,.5)
    ln(16,743,984,743)
    title(16,770,"d","Within-donor state differences")
    tx(984,770,"MG2 minus MG0   /   log2 CPM",10,gray,FALSE,1)
    for(i in 1:2){
      g<-fg[i];x<-if(i==1)16 else 530
      a<-sig[sig$gene==g,];tx(x,805,g,11,if(i==1)teal else vio,TRUE)
      tx(x+103,805,sprintf("Median %+.3f   |   %d of %d positive",a$median,a$positive,a$n),10,ink)
      rect(x,825,x+437,838,col="#DCE5E8",border=NA)
      rect(x,825,x+437*a$positive/a$n,838,col=if(i==1)teal else vio,border=NA)
      if(extra){
        b<-qdraw[qdraw$metric=="median"&qdraw$gene==g,]
        tx(x,862,sprintf("Equal yield     %+.3f  [%+.3f, %+.3f]",b$median,b$pct025,b$pct975),10,ink)
      }
    }
    tx(16,899,if(extra)"Equal yield shows the median and central 95% range over 1,000 draws of 20 nuclei per donor per state." else "Equal-yield analysis was not run.",9.5,gray)
    tx(16,922,"These exploratory transcript scores do not measure amyloid uptake, degradation or clearance.",9.5,gray)
  }
  render<-function(device){
    file<-fp(fd,paste0("Stage2_1_summary.",device))
    if(device=="pdf")pdf(file,width=7.55,height=7.55*938/1000,pointsize=10,useDingbats=FALSE)
    if(device=="png")png(file,width=3000,height=2814,res=397,pointsize=10,bg="white")
    on.exit(dev.off());plot_overview()
  }
  render("pdf");if(capabilities("png"))render("png")
  writeLines(c("AD9 | Stage 2.1. Exploratory extension. Donors are the observation unit.",
       "All = pooled PFC microglia. Paired = within-donor MG2 minus MG0, using nonAD MG0 for gene and score reference.",
       "Functional labels are provisional proxies. GABARAP is a design label only. It failed the expression gate; the retained pair is ETNK1 and SELENOI.",
       "HC3 pointwise 95% intervals. BH n includes unavailable tests. LOO holds all derived variables fixed.",
       "D34=M3-M4; D14=M1-M4. Paired predictors are separate log2 CPM differences. I34 and I14 ineligible.",
       "No readout of amyloid clearance or metabolic flux. No independent test of causality.",
       if(extra)"Raw checks run: 1,000 draws and five donor folds. Draw ranges are not confidence intervals." else "PARTIAL: raw checks were skipped.",
       paste("Primary estimated / planned",sum(!is.na(main$p)),nrow(main)),
       paste("Primary BH < .05",sum(main$q_BH<.05,na.rm=TRUE)),
       paste("Interaction BH < .05",sum(int$q_BH<.05,na.rm=TRUE)),
       paste("Diagnosis BH < .05",sum(dz$q_BH<.05,na.rm=TRUE))),fp(share,"Run_summary.txt"))
  writeLines(capture.output(sessionInfo()),fp(share,"R_sessionInfo.txt"))
  saveRDS(list(S=S,C=C,indices=idset,ids=id,design=mods,genes=measured,diagnosis=dx),fp(ld,"analysis_inputs.rds"))
  zz<-list.files(share,recursive=TRUE)
  wr(data.frame(file=zz,md5=unname(tools::md5sum(fp(share,zz)))),"manifest",share)
  logmsg("Done. Aggregate results: ",share)
  status(if(extra)"COMPLETE" else "CORE_ONLY - raw checks skipped")
  success<-TRUE
  invisible(out)
}
run21()
})
