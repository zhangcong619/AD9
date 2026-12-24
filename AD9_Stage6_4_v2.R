# AD9  |  R source only  |  F4
# Local input directory: AD9_Stage6_4_v2/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage6_4_v2.zip
# Archive SHA-256: 61a878c9f5cd9ba67b6837392bd22e7f1d803dd2be1a78d209ff1541884e03e0
# Original R SHA-256: 23bf0bbd4b1f3ad3878d48cc0498431ad94ed84e17edac550a76118a32bf9e5f
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9 Stage 6.4 v2   |   Frozen Result 4   |   Reproduction and art
# Place this file in E:/AD9/ and run
# source("E:/AD9/AD9_Stage6_4_v2.R", encoding="UTF-8")
#
# Base R only. No new models, selection, clustering, bandwidths or resampling.
# SHA-256 provenance and panel-to-file mapping are included in the inputs.
local({
  suppressPackageStartupMessages(library(grid))
  library(grDevices)
  library(stats)
  library(utils)
  # A new run directory is created every time, even within the same second.
  root <- Sys.getenv("AD9_ROOT","E:/AD9/")
  if (!dir.exists(root)) stop("Create E:/AD9/ or set AD9_ROOT to an existing project root.")
  root <- normalizePath(root, winslash="/", mustWork=TRUE)
  project <- file.path(root,"AD9_Stage6_4_v2")
  fontname <- Sys.getenv("AD9_FONT","Arial")
  if (!all(capabilities(c("cairo","png","tiff")))) stop("Cairo, PNG and TIFF devices are needed.")
  path_new <- function(d) {
    if (!dir.exists(d) && !dir.create(d,recursive=TRUE)) stop("Cannot create ",d)
    d
  }
  run_dir <- function() {
    pre <- file.path(path_new(file.path(project,"Rebuild")),format(Sys.time(),"%Y%m%d_%H%M%S"))
    for(i in 0:999) {
      a <- if(i==0) pre else paste0(pre,"_",i)
      if (dir.create(a,showWarnings=FALSE)) return(a)
    }
    stop("No writable run folder.")
  }
  out <- run_dir()
  figs <- path_new(file.path(out,"Figures"))
  audit <- path_new(file.path(out,"Audit"))
  word <- path_new(file.path(out,"Word"))
  checks <- data.frame(check=character(),status=character())
  verify <- function(label,x) {
    if(!length(x) || !isTRUE(all(x))) stop("Source verification failed: ",label,call.=FALSE)
    checks <<- rbind(checks,data.frame(check=label,status="PASS"))
    invisible(TRUE)
  }
  close_to <- function(x,y,tol=1e-8) length(x)==length(y) && all(is.finite(x)) &&
     all(abs(x-y)<=tol)
  use_data <- function() {
    inp <- file.path(project,"Inputs")
    if (!dir.exists(inp)) stop("Missing frozen input directory: ",inp,call.=FALSE)
    index <- file.path(inp,"Index.csv")
    verify("Frozen file index",file.exists(index) && unname(tools::md5sum(index))==index_hash)
    ix <- read.csv(index,stringsAsFactors=FALSE,check.names=FALSE)
    p <- file.path(inp,ix$file)
    verify("Input count and availability",!anyDuplicated(ix$file) && all(file.exists(p)))
    verify("Input hashes",unname(tools::md5sum(p))==ix$md5)
    cat("Verified",length(p),"frozen files in",inp,"\n")
    file.copy(index,file.path(audit,"Verified_files.csv"))
    inp
  }
  # 1. Data loading and integrity checks. Input CSV names preserve their
  # source archive names. No threshold is selected during this process.
  get_map <- function(){
    m <- read.csv(file.path(inp,"Panel_sources.csv"),check.names=FALSE,stringsAsFactors=FALSE)
    setNames(paste0(m$panel,"_",m$key),m$key)
  }
  load_data <- function(){
    data_key <<- get_map()
    setNames(lapply(names(data_key),function(k)read.csv(file.path(inp,paste0(k,".csv")),
         fileEncoding="UTF-8-BOM",na.strings=c("NA",""),stringsAsFactors=FALSE,check.names=FALSE)),
         names(data_key))
  }
  data_key <- NULL

  # 2. Donor bookkeeping and integrity checks. No models are fitted here.
  prep <- c("Fresh","Frozen")
  lab <- c(Fresh="FreshMG",Frozen="PsychAD",DLPFC="DLPFC",MTG="MTG",GSE204702="GSE204702")
  dx0 <- c("Alzheimer disease","normal")
  measures <- c("HAAO","QPRT","D","NAMPT","B")
  rx <- c("nonAD","earlyAD","lateAD")
  take <- function(table,cc,k) {
    a <- table[table$cohort==cc & table$metric==k,]
    stopifnot(nrow(a)==1)
    a
  }
  eligible <- function(){
    a <- z$selection
    a$comp <- vapply(seq_len(nrow(a)),function(i){
      sum(z$share$cohort==a$cohort[i]&z$share$diagnosis==a$diagnosis[i]&z$share$N>=20)
    },integer(1))
    a[c("cohort","diagnosis","total","comp","eligible","pct")]
  }
  # Display coordinates only. All coefficients and CIs are read from frozen files.
  # Empirical percentile steps span [100(i-1)/n,100i/n]. Ties keep their full width.
  rank_data <- function(cc,j){
    a <- subset(z$share,cohort==cc & diagnosis==dx0[j] & N>=20)
    a <- a[order(a$Apct,a$id),c("cohort","diagnosis","id","N","nA","Apct")]
    a$p_lo <- 100*(seq_len(nrow(a))-1)/nrow(a)
    a$p_hi <- 100*seq_len(nrow(a))/nrow(a)
    a
  }
  hist4 <- function(cc,j){
    d <- subset(z$pairs,cohort==cc & diagnosis==dx0[j])
    cuts <- seq(-5,6,.5)
    m <- tabulate(cut(d$B,breaks=cuts,right=FALSE,labels=FALSE),length(cuts)-1)
    data.frame(cohort=cc,diagnosis=dx0[j],lo=head(cuts,-1),hi=tail(cuts,-1),
               n=m,pct=100*m/nrow(d))
  }
  rosmarks <- function(g){
    a <- subset(z$ros,group==g)
    a <- a[order(a$NAMPT,a$id),]
    a$centre <- floor(a$NAMPT*4)/4+.125
    a$row <- ave(seq_len(nrow(a)),a$centre,FUN=seq_along)
    a
  }
  external <- function(cc){
    a <- subset(z$outside,cohort==cc)
    a <- a[order(a$B,a$id),c("cohort","id","B")]
    # Separate visually adjacent points without jittering any expression value.
    u <- a$B*139/12.6
    offsets <- seq(-8.6,8.6,by=.1)
    a$offset_pt <- NA_real_
    for(i in seq_along(u)){
      before <- seq_len(i-1L)
      choice <- c(-8.6,1.5,-4.9,5.6,-1.4,8.6)[(i-1L)%%6L+1L]
      ys <- offsets[order(abs(offsets-choice))]
      distances <- vapply(ys,function(y)min(c(50,(u[before]-u[i])^2+(a$offset_pt[before]-y)^2)),numeric(1))
      j <- which(distances>=3.35^2)
      a$offset_pt[i] <- if(length(j))ys[j[1L]]else ys[which.max(distances)]
    }
    a
  }

  paircentres <- function(cc,j){
    d <- if(j==1)z$ad else z$ctrl
    n <- take(d,cc,"NAMPT")
    a <- take(d,cc,"D")
    data.frame(cohort=cc,diagnosis=dx0[j],n=n$n,H_D=a$meanH,T_D=a$meanT,
               H_NAMPT=n$meanH,T_NAMPT=n$meanT,dD=a$avg,dNAMPT=n$avg)
  }
  check_bh <- function(x,label,method="BH",family=length(x$p)) {
     v <- p.adjust(x$p,method=method,n=family)
     # The archived routines ignore non-estimable tests in BH families.
     if(anyNA(x$p) && method=="BH")v <- p.adjust(x$p,"BH")
     ok <- !is.na(v)
     verify(label,identical(is.na(x$q),is.na(v))&&close_to(x$q[ok],v[ok]))
  }
  reconcile <- function(z){
    verify("Input table count",length(z)==30)
    s <- z$share; p <- z$pairs; e <- eligible()
    verify("Candidate pool",nrow(s)==848 && !anyDuplicated(s$id))
    verify("Composition percentages",close_to(100*s$nA/s$N,s$Apct) &&
      close_to(100*s$nH/s$N,s$Hpct) && all(s$nA+s$nH<=s$N))
    verify("Composition denominator",identical(as.integer(e$comp),c(58L,39L,402L,306L)))
    verify("Paired donors",setequal(s$id[s$nA>=20 & s$nH>=20],p$id)&&!anyDuplicated(p$id))
    verify("Same labels across sources",all(s$diagnosis[match(p$id,s$id)]==p$diagnosis) &&
        all(s$nA[match(p$id,s$id)]==p$T_n & s$nH[match(p$id,s$id)]==p$H_n))
    for(cc in prep){
      a <- subset(s,cohort==cc & N>=20)
      b <- subset(p,cohort==cc)
      for(j in 1:2){
        label <- paste(cc,dx0[j]); v <- subset(e,cohort==cc & diagnosis==dx0[j])
        u <- subset(z$banks,cohort==cc & diagnosis==dx0[j])
        t <- subset(b,diagnosis==dx0[j])
        verify(paste(label,"denominators"),sum(u$total)==v$total && v$total==sum(s$cohort==cc&s$diagnosis==dx0[j]) &&
          sum(u$n20)==v$eligible && nrow(t)==v$eligible && close_to(100*v$eligible/v$total,v$pct))
        f <- rank_data(cc,j)
        verify(paste(label,"all fractions incl. zeros"),nrow(f)==v$comp && sum(f$Apct==0)==sum(a$diagnosis==dx0[j]&a$nA==0)&&
           all(diff(f$Apct)>=0) && tail(f$p_hi,1)==100)
        u0 <- hist4(cc,j)
        verify(paste(label,"B bins"),sum(u0$n)==v$eligible && close_to(sum(u0$pct),100))
        for(g in c("HAAO","QPRT","NAMPT")){
          q <- subset(z$zeros,cohort==cc & diagnosis==dx0[j] & gene==g)
          h <- t[[paste0("H_",g)]]==0; x <- t[[paste0("T_",g)]]==0
          verify(paste(label,"zeros",g),all(c(sum(h),sum(x),sum(h&x))==c(q$zero_H,q$zero_T,q$zero_both)))
        }
        for(g in measures){
          r <- take(if(j==1)z$ad else z$ctrl,cc,g)
          verify(paste(label,"published means",g),nrow(t)==r$n && close_to(c(mean(t[[g]]),
           mean(t[[paste0("H_",g)]]),mean(t[[paste0("T_",g)]])),c(r$avg,r$meanH,r$meanT)))
        }
      }
      for(g in c("Apct","Hpct")){
        r <- take(z$fractions,cc,g)
        verify(paste(cc,g,"composition model n and groups"),r$n==nrow(a) &&
          r$AD==sum(a$dx==1) && r$normal==sum(a$dx==0) &&
          close_to(c(mean(a[[g]][a$dx==1]),mean(a[[g]][a$dx==0])),c(r$mean_AD,r$mean_normal)))
      }
      for(g in measures){
        v <- take(z$inter,cc,g)
        verify(paste(cc,"interaction means",g),v$AD==sum(b$diagnosis==dx0[1]) &&
          v$normal==22 && v$n==nrow(b) &&
          close_to(c(v$mean_AD,v$mean_normal),c(take(z$ad,cc,g)$avg,take(z$ctrl,cc,g)$avg)))
      }
      for(k in c(10,20,50)){
        h <- subset(z$threshold,cohort==cc & cut==k)
        a <- subset(z$banks,cohort==cc & diagnosis==dx0[1])
        verify(paste(cc,"threshold",k),all(h$n==sum(a[[paste0("n",k)]]))&&nrow(h)==5)
      }
      for(g in c("D","NAMPT","B")){
        h <- subset(z$mix,cohort==cc & metric==g)
        verify(paste(cc,"mixture identity",g),close_to(h$beta[h$term=="observed"],sum(h$beta[h$term!="observed"])))
      }
    }
    for(nm in c("pairs","outside","matched")){
      a <- z[[nm]]
      for(g in measures)verify(paste(nm,"paired differences",g),
        close_to(a[[g]],a[[paste0("T_",g)]]-a[[paste0("H_",g)]]))
      for(st in c("T_","H_")){
        getg <- function(k)a[[paste0(st,k)]]
        verify(paste(nm,st,"D and B"),close_to(getg("D"),(getg("HAAO")+getg("QPRT"))/2)&&
          close_to(getg("B"),log2((1+getg("NAMPT"))/(1+getg("D")))))
      }
    }
    for(nm in c("fractions","inter","panelDx","slopes","single","mix","gateDx","seaDx","other","depth","markerMeans","ad","ctrl","detect","quadrants"))
       check_bh(z[[nm]],paste("BH reconciliation",nm))
    for(k in c(10,20,50))check_bh(subset(z$threshold,cut==k),paste("A12 threshold BH",k))
    for(k in unique(z$models$setting))check_bh(subset(z$models,setting==k),paste("Alternate model BH",k))
    verify("Interaction and pathology families",nrow(z$inter)==10 && nrow(z$panelDx)==14 &&
        nrow(z$slopes)==30 && all(z$slopes$q>.05) && round(min(z$inter$q),3)==.917)
    verify("Depth tests, 8-test Holm",nrow(z$depthTests)==8 &&close_to(z$depthTests$Holm,p.adjust(z$depthTests$p,"holm")))
    for(cc in unique(z$matched$cohort)){
      t <- subset(z$matched,cohort==cc); v <- subset(z$depth,cohort==cc)
      verify(paste(cc,"depth means"),all(v$n==nrow(t)) && close_to(v$avg,colMeans(t[v$metric])))
    }
    for(cc in c("DLPFC","MTG","GSE204702")){
      a <- external(cc);m <- take(z$markerMeans,cc,"B")
      verify(paste(cc,"external donor marks"),nrow(a)==m$n && close_to(mean(a$B),m$avg) &&
        all(a$B>=-6 & a$B<6)&& !anyDuplicated(a$id))
    }
    for(g in c("NAMPT","KYNU")){
      v <- subset(z$refit,gene==g)
      for(k in rx){
        r <- subset(z$rg,stratum==k & gene==g)
        t <- z$ros[z$ros$group==k,g]
        verify(paste(g,k,"ROSMAP median and IQR"),r$n==length(t) && sum(t>0)==r$positive &&
           close_to(quantile(t,c(.25,.5,.75)),c(r$Q1,r$median,r$Q3)))
      }
      V <- as.matrix(subset(z$cov,gene==g)[rx[2:3]])
      E <- as.matrix(subset(z$ellipse,gene==g)[rx[2:3]])
      verify(paste(g,"archived 95% joint region"),all(v$group==rx[2:3])&&nrow(E)==361 &&
        close_to(diag(V),v$se^2) && max(abs(mahalanobis(E,v$beta,V)-qchisq(.95,2)))<1e-7)
    }
    verify("ROSMAP planned family",nrow(z$refit)==36 &&
      close_to(z$refit$q100,p.adjust(z$refit$p,"BH",n=100)))
  }
  save_plotdata <- function(){
    write_table(eligible(),"Plot_4a_eligibility")
    for(fun in c("rank_data","hist4","paircentres")){
      a <- do.call(rbind,lapply(prep,function(cc)do.call(rbind,lapply(1:2,function(j)get(fun)(cc,j)))))
      write_table(a,switch(fun,rank_data="Plot_4b_percentiles",hist4="Plot_4c_histogram",paircentres="Plot_4d_state_means"))
    }
    write_table(do.call(rbind,lapply(rx,rosmarks)),"Plot_4e_dots")
    write_table(do.call(rbind,lapply(c("DLPFC","MTG","GSE204702"),external)),"Plot_S4f_donors")
  }


  # 2. Shared artwork system. Point coordinates start at the upper left.
  # Final plates are 180 x 170 mm. Cairo embeds the fonts in PDF.
  W <- 180*72/25.4
  H <- 170*72/25.4
  ink <- "#142F47"; grey <- "#3C566C"; rule <- "#CEDAE0"; light <- "#F0F5F7"
  teal <- "#007769"; sea <- "#00695E"; blue <- "#305F9A"; rust <- "#B63F23"
  violet <- "#754E88"; white <- "#FFFFFF"; mute <- "#92A5B3"
  groupcol <- c(blue,teal,violet)
  shade <- function(col,t) adjustcolor(col,alpha.f=t)
  tint <- function(col,t) colorRampPalette(c(white,col))(101)[round(t*100)+1]
  ux <- function(x)unit(x/W,"npc")
  uy <- function(y)unit(1-y/H,"npc")
  hh <- function(h)unit(h/H,"npc")
  tr <- function(x,lim,vs)vs[1]+diff(vs)*(x-lim[1])/diff(lim)
  pm <- function(x,digits=3)sub("^-","\u2212",sprintf(paste0("%+.",digits,"f"),x))
  dx <- function(x) sub("^-","\u2212",as.character(x))
  Tt <- function(x,y,lab,sz=7,col=ink,b=FALSE,al="left",it=FALSE,rot=0) {
    grid.text(as.character(lab),x=ux(x),y=uy(y),hjust=match(al,c("left","mid","right"))/2-.5,
              vjust=.5,rot=rot,gp=gpar(fontfamily=fontname,fontsize=sz,
                  fontface=1L+as.integer(b)+2L*as.integer(it),col=col,lineheight=1.02))
  }
  C <- function(x,y,lab,sz=7,col=ink,b=FALSE,it=FALSE,rot=0)
       Tt(x,y,lab,sz,col,b,"mid",it,rot)
  R <- function(x,y,lab,sz=7,col=ink,b=FALSE,it=FALSE)
       Tt(x,y,lab,sz,col,b,"right",it)
  L <- function(x1,y1,x2,y2,co=rule,lw=.67,lt=1)
    grid.segments(ux(x1),uy(y1),ux(x2),uy(y2),
      gp=gpar(col=co,lwd=lw,lty=lt,lineend="butt"))
  bar <- function(x,y,w,h,fill,border=NA,lw=.55)
      grid.rect(ux(x),uy(y),width=ux(w),height=hh(h),just=c("left","top"),
                gp=gpar(fill=fill,col=border,lwd=lw))
  pt <- function(x,y,r=1.7,fill=teal,co=NA,lw=.65)
      grid.circle(ux(x),uy(y),r=ux(r),gp=gpar(col=co,fill=fill,lwd=lw))
  pl <- function(x,y,co=ink,lw=1,lt=1)
      grid.lines(ux(x),uy(y),gp=gpar(col=co,lwd=lw,lineend="round",lty=lt,linejoin="round"))
  poly <- function(x,y,fill,bor=NA,lw=.5)
      grid.polygon(ux(x),uy(y),gp=gpar(fill=fill,col=bor,lwd=lw,linejoin="round"))
  dia <- function(x,y,r,cl) poly(x+c(-1,0,1,0)*r,y+c(0,-1,0,1)*r,cl)
  titlep <- function(x,y,l,s,sz=8.85) {
    Tt(x,y-.6,l,11.7,sea,TRUE)
    Tt(x+11.2,y,s,sz,ink,TRUE)
  }
  preview <- function(fun,name,dpi=195){
    png(file.path(root,name),width=180,height=170,units="mm",res=dpi,type="cairo",bg=white)
    on.exit(dev.off())
    grid.newpage()
    fun()
  }


  # 3. Figure 4. Use area for eligible fractions and common percentiles
  # for composition. Candidate denominators are not expression denominators.
  casecols <- c(rust,blue)
  diagname <- c("AD","Control")
  ci <- function(a,d=2)paste0(pm(a$beta,d)," [",pm(a$lo,d),", ",pm(a$hi,d),"]")
  fmtq <- function(x)vapply(x,function(k)if(k<.001)"<0.001" else if(k<.1)sprintf("%.4f",k) else sprintf("%.3f",k),character(1))
  pct <- function(x,d=2)paste0(sprintf(paste0("%.",d,"f"),x),"%")
  key <- function(x,y,co,s,sz=7.1){
    bar(x,y-2.45,5,5,co)
    Tt(x+7.4,y,s,sz,co,TRUE)
  }
  sq <- function(x,y,w,col,bd=NA,bw=.57)bar(x-w/2,y-w/2,w,w,col,bd,bw)
  a4 <- function(){
    titlep(4,8,"a","Donor eligibility",9.25)
    v <- eligible()
    for(i in 1:2){
      x <- 49+(i-1)*93
      C(x,22,c("FreshMG cells","PsychAD nuclei")[i],7.46,ink,TRUE)
      L(x-42,28,x+42,28)
      for(j in 1:2){
        r <- subset(v,cohort==prep[i]&diagnosis==dx0[j])
        xx <- x+c(-22.2,22.2)[j];cl <- casecols[j]
        C(xx,35,diagname[j],7.15,cl,TRUE)
        sq(xx,61,38,white,ink,.75)
        side <- 38*sqrt(r$comp/r$total)
        bar(xx-19,80-side,side,side,tint(cl,.21),ink,.61)
        sq(xx-19+side/2,80-side/2,38*sqrt(r$eligible/r$total),cl)
        C(xx,88.7,pct(r$pct,1),8.2,cl,TRUE)
        C(xx,100.1,paste(r$eligible,"/",r$total),6.97,cl,TRUE)
        C(xx,112.5,paste(r$comp,"/",r$total),6.96,grey)
      }
    }
    L(6,120,185,120)
    sq(9,129,5.2,white,ink,.91)
    Tt(17,129,"All candidates",7.02,ink,TRUE)
    sq(9,153,5.2,"#CEDBE5",grey,.5);Tt(17,153,"Composition",7.03,grey,TRUE)
    Tt(72,153,"\u226520 microglia in total",6.94,grey)
    bar(6.4,138.5,2.6,5.2,rust);bar(9,138.5,2.6,5.2,blue)
    Tt(17,141,"Paired (%)",7.03,ink,TRUE)
    Tt(72,141,"\u226520 in each state",6.94,grey)
    R(185,129,"Area = share of donors",6.87,grey)
  }
  b4 <- function(){
    titlep(199,8,"b","ADAM fraction by diagnosis",9.25)
    key(424,8,rust,"AD");key(455,8,blue,"Control")
    C(202,62,"ADAM (% of microglia)",6.97,grey,TRUE,rot=90)
    Y <- function(f)tr(asinh(f/2),c(0,asinh(100/2)),c(86,28))
    ticks <- c(0,1,3,10,30,100)
    R(220,Y(ticks),ticks,6.58,grey)
    for(i in 1:2){
      cc <- prep[i]; a <- take(z$fractions,cc,"Apct")
      x <- 226+(i-1)*146;w <- 128
      X <- function(v)x+w*v/100
      C(X(50),21,paste0(lab[i],"    n = ",a$n),7.73,ink,TRUE)
      for(k in ticks)L(x,Y(k),x+w,Y(k),rule,.57)
      for(k in c(0,25,50,75,100))L(X(k),28,X(k),86,rule,.54)
      xx <- yy <- list()
      for(j in 1:2){
        r <- rank_data(cc,j);cl <- casecols[j]
        xx[[j]] <- X(c(rbind(r$p_lo,r$p_hi)))
        yy[[j]] <- Y(rep(r$Apct,each=2))
        mu <- c(a$mean_AD,a$mean_normal)[j]
        C(x+c(26,101)[j],111.8,paste0(pct(mu),"   ",sum(r$Apct==0)," at 0%"),6.99,cl,TRUE)
      }
      poly(c(xx[[1]],rev(xx[[2]])),c(yy[[1]],rev(yy[[2]])),"#D8EBE7")
      for(j in 2:1)pl(xx[[j]],yy[[j]],casecols[j],1.38)
      C(X(c(0,25,50,75,100)),92,c(0,25,50,75,100),6.52,grey)
      C(X(50),140,ci(a),8.42,sea,TRUE)
      C(X(50),152.5,if(i==1)paste("BH q =",fmtq(a$q)) else "BH q = 2.84 \u00d7 10\u207b\u00b9\u2070",7.1,ink,TRUE)
    }
    
    C(360,101.6,"Donor percentile within diagnosis",6.91,grey,TRUE)
    Tt(197,112,"Mean",6.67,grey,TRUE)
    C(351.5,125.4,"Adjusted AD \u2212 control, percentage points [95% CI]",7.39,ink,TRUE)
  }
  c4 <- function(){
    titlep(4,174,"c","Paired differences in the log ratio",9.02)
    key(192,174,rust,"AD");key(223,174,blue,"Control")
    Tt(5,187,"B = log\u2082[(NAMPT + 1) / (D + 1)]",7.05,grey,TRUE)
    R(259,187,"Dashed lines mark group means",6.9,grey)
    Y <- function(x)tr(x,c(0,30),c(249,207))
    C(7,231,"Donors (%)",6.94,grey,TRUE,rot=90)
    R(21,Y(seq(0,30,10)),seq(0,30,10),6.54,grey)
    for(i in 1:2){
      x <- 25+(i-1)*122;cc <- prep[i]
      X <- function(q)tr(q,c(-5,6),c(x,x+109))
      C(x+54,198.5,paste(lab[cc],"  n =",take(z$inter,cc,"B")$n),7.43,ink,TRUE)
      for(k in seq(0,30,10))L(x,Y(k),x+109,Y(k),rule,.6)
      L(X(0),207,X(0),249,grey,.77)
      for(j in 1:2){
        m <- take(if(j==1)z$ad else z$ctrl,cc,"B")
        d <- hist4(cc,j);cl <- casecols[j]
        xx <- X(c(rbind(d$lo,d$hi))); yy <- Y(rep(d$pct,each=2))
        poly(c(xx[1],xx,tail(xx,1)),c(Y(0),yy,Y(0)),shade(cl,.27))
        pl(xx,yy,cl,1.12)
        C(x+c(23,87)[j],273.4,paste0(pm(m$avg),"  (n=",m$n,")"),6.83,cl,TRUE)
      }
      for(j in 1:2){
        m <- take(if(j==1)z$ad else z$ctrl,cc,"B")
        L(X(m$avg),207,X(m$avg),249,casecols[j],1.1,if(j==1)"33"else "12")
      }
      C(X(seq(-4,6,2)),255,dx(seq(-4,6,2)),6.54,grey)
      m <- take(z$inter,cc,"B")
      C(x+54.5,300,ci(m,3),7.59,ink,TRUE)
      C(x+54.5,312,paste0("BH q = ",fmtq(m$q)),7,grey)
    }
    C(141,264,"ΔB   ADAM − Homeo (log₂ units)",6.86,grey,TRUE)
    Tt(4,273.4,"Mean",6.73,grey,TRUE)
    C(133,286.5,"Adjusted AD \u2212 control in \u0394B (log\u2082 units) [95% CI]",7.16,ink,TRUE)
  }
  # d. Transcripts on their own CPM axes, not ratios of raw group means.
  d4 <- function(){
    titlep(270,174,"d","Expression in the two states",9.05)
    Tt(271,187,"D = (HAAO + QPRT) / 2",7.04,grey,TRUE)
    bar(411,184.5,6,5,tint(ink,.26));Tt(420,187,"Homeo",6.94,ink)
    bar(460,184.5,6,5,ink);Tt(469,187,"ADAM",6.94,ink)
    dl <- 394; dr <- 404
    X <- function(q)dl-q*65/30
    U <- function(q)dr+q*65/130
    C(360,201,"D (CPM)",7.23,sea,TRUE)
    C(438,201,"NAMPT (CPM)",7.23,rust,TRUE)
    C(309,201,"\u0394D",7.03,grey,TRUE)
    R(506,201,"\u0394NAMPT",6.9,grey,TRUE)
    for(k in c(0,10,20,30))L(X(k),208,X(k),299,rule,.54)
    for(k in c(0,40,80,120))L(U(k),208,U(k),299,rule,.54)
    for(i in 1:2){
      co <- prep[i];yb <- 218+(i-1)*48.5
      C(274,yb+10,lab[co],6.91,ink,TRUE,rot=90)
      for(j in 1:2){
        y <- yb+(j-1)*20.2;m <- paircentres(co,j)
        Tt(281,y,c("AD","Ctrl")[j],6.72,casecols[j],TRUE)
        R(323,y,pm(m$dD,2),6.8,sea,TRUE)
        R(506,y,pm(m$dNAMPT,2),6.84,rust,TRUE)
        for(k in 1:2){
          l <- X(c(m$H_D,m$T_D)[k]);r <- U(c(m$H_NAMPT,m$T_NAMPT)[k])
          top <- y+c(-6.6,.45)[k]
          bar(l,top,dl-l,6,if(k==1)tint(teal,.29)else teal)
          bar(dr,top,r-dr,6,if(k==1)tint(rust,.29)else rust)
        }
      }
    }
    L(282,252,506,252)
    C(X(c(30,20,10,0)),303.5,c(30,20,10,0),6.62,grey)
    C(U(c(0,40,80,120)),303.5,c(0,40,80,120),6.62,grey)
    C(391,314.5,"Means in paired donors     \u0394 = ADAM \u2212 Homeo",6.87,grey)
  }


  e4 <- function(){
    titlep(4,335,"e","ROSMAP group contrasts",9.12)
    Tt(139,335,"MG2 − MG0 (log₂ CPM)",7.05,grey,TRUE)
    R(505,335,"113 paired donors",7.2,grey,TRUE)
    Tt(5,349,"NAMPT",7.32,rust,TRUE,it=TRUE)
    C(109,349,"One dot per donor",7.02,ink,TRUE)
    R(201,349,"Median",7.07,grey,TRUE)
    X <- function(v)tr(v,c(-1.5,3.5),c(45,168))
    for(t in -1:3)L(X(t),356,X(t),442,if(t==0)ink else rule,.64,if(t==0)"42"else 1)
    for(i in 1:3){
      r <- subset(z$rg,stratum==rx[i] & gene=="NAMPT")
      t <- rosmarks(rx[i]);col <- groupcol[i];y <- 381+(i-1)*30
      Tt(5,y-14,rx[i],7.16,col,TRUE)
      Tt(5,y-3,paste(r$positive,"/",r$n),6.94,grey)
      L(45,y,168,y,mute,.69)
      pt(X(t$centre),y+0.07-t$row*3.24+1.35,1.44,col)
      L(X(r$median),y+.3,X(r$median),y+3.4,ink,.85)
      dia(X(r$median),y+2,2.15,ink)
      R(201,y-9,pm(r$median),7.3,col,TRUE)
    }
    C(X(-1:3),450,dx(-1:3),6.7,grey)
    Tt(5,462,"Counts show donors with higher NAMPT in MG2",6.98,grey)
    dia(7.6,473,2.49,ink)
    Tt(14,473,"Median before binning",6.93,ink,TRUE)
    R(201,473,"Bin width 0.25",6.99,grey)
    L(205,348,205,477)
    C(281,353,"Joint 95% Wald regions",7.14,ink,TRUE)
    U <- function(x)tr(x,c(-1,.5),c(240,335))
    V <- function(y)tr(y,c(-1,.5),c(457,362))
    t <- c(-1,-.5,0,.5)
    for(j in t){
      L(U(j),362,U(j),457,if(j==0)grey else rule,.65,if(j==0)"42" else 1)
      L(240,V(j),335,V(j),if(j==0)grey else rule,.65,if(j==0)"42" else 1)
    }
    C(U(t),462.5,dx(t),6.49,grey);R(236,V(t),dx(t),6.49,grey)
    C(287,473,"earlyAD \u2212 nonAD",6.93,grey,TRUE)
    C(212,411,"lateAD \u2212 nonAD",6.92,grey,TRUE,rot=90)
    Tt(349,353,"Adjusted difference [95% CI]",7.17,ink,TRUE)
    for(i in 1:2){
      g <- c("NAMPT","KYNU")[i];co <- c(rust,teal)[i]
      ell <- subset(z$ellipse,gene==g)
      b <- subset(z$refit,gene==g)
      poly(U(ell$earlyAD),V(ell$lateAD),shade(co,.135),co,1.04)
      if(i==1)pt(U(b$beta[1]),V(b$beta[2]),2.36,co) else dia(U(b$beta[1]),V(b$beta[2]),2.86,co)
      y <- 367+(i-1)*47.7
      if(i==1)pt(352,y,2.2,co)else dia(352,y,2.62,co)
      Tt(358,y,g,7.47,co,TRUE,it=TRUE)
      for(j in 1:2){
        Tt(349,y+j*13.75,b$group[j],6.99,ink,TRUE)
        R(505,y+j*13.75,ci(b[j,],3),7.07,ink)
      }
    }
    pt(U(0),V(0),1.94,white,ink,1.06)
    L(348,451,505,451)
    Tt(349,460,"Reference group   nonAD",6.97,grey,TRUE)
    Tt(349,472,"Both regions include the origin",6.95,grey)
  }

  fig4 <- function(){
    a4();b4();c4();d4();e4()
    L(4,c(162,323.5),506,c(162,323.5))
    L(192,4,192,157);L(264.5,168,264.5,318)
  }

  # 4. Supplementary plate. No fitted curves or simulated donor observations.
  prepc <- c(blue,violet)
  aS4 <- function(){
    titlep(4,8,"a","Minimum yield per state",9.02)
    R(247,8,"ADAM \u2212 Homeo, 95% CI",6.95,grey,TRUE)
    C(8,82,"\u0394 expression (CPM)",6.91,grey,TRUE,rot=90)
    Y <- function(x)tr(x,c(-12,4),c(119,44))
    ticks <- seq(-12,4,4)
    R(27,Y(ticks),dx(ticks),6.68,grey)
    for(i in 1:2){
      cc <- prep[i];m <- 83+109.5*(i-1)
      C(m,21,lab[cc],7.71,prepc[i],TRUE)
      L(m-51,26,m+51,26,prepc[i],1)
      x0 <- m+c(-27,27)
      for(j in 1:2){
        x <- x0[j]+c(-15.5,0,15.5)
        g <- c("HAAO","QPRT")[j]; co <- c(teal,blue)[j]
        r <- subset(z$threshold,cohort==cc&metric==g)
        C(x0[j],33.9,g,7.49,co,TRUE,it=TRUE)
        bar(x[1]-9,42,50,77,tint(co,.042))
        for(k in ticks)L(x[1]-9,Y(k),x[3]+9,Y(k),if(k==0)grey else rule,.61,if(k==0)"42" else 1)
        for(k in 1:3){
          xx <- x[k]
          bar(xx-3.05,Y(r$hi[k]),6.1,Y(r$lo[k])-Y(r$hi[k]),tint(co,.28))
          L(xx,Y(r$lo[k]),xx,Y(r$hi[k]),co,.67)
          L(xx-2.94,Y(c(r$lo[k],r$hi[k])),xx+2.94,Y(c(r$lo[k],r$hi[k])),co,.87)
          pt(xx,Y(r$avg[k]),2.26,if(r$q[k]<.05)co else white,co,.98)
        }
        C(x,125.4,r$cut,6.81,ink,TRUE)
        C(x,136.5,r$n,6.45,grey)
      }
    }
    R(27,125.4,"Min.",6.69,grey,TRUE);R(27,136.5,"n",6.92,grey,TRUE,it=TRUE)
    pt(9,149.5,2.32,white,blue,1.03)
    Tt(15,149.5,"PsychAD   QPRT",6.9,blue,TRUE)
    R(247,149.5,"\u22120.79 [\u22125.05, +3.48] CPM    q = 0.785",6.94,grey)
  }
  bS4 <- function(){
    titlep(258,8,"b","Transcript detection by state",9.03)
    R(505,8,"AD donors",7,grey,TRUE)
    pt(263,21,2.1,white,ink,1.15);Tt(268,21,"Homeo",6.99,ink,TRUE)
    dia(306,21,2.71,ink);Tt(311,21,"ADAM",6.99,ink,TRUE)
    R(505,21,"\u0394 in percentage points    * q < 0.05",6.97,grey)
    genes <- c("KYNU","HAAO","KMO","AFMID","QPRT")
    y <- 49+17.4*(0:4)
    Tt(259,y,genes,7.23,ink,TRUE,it=TRUE)
    for(i in 1:2){
      cc <- prep[i]; co <- prepc[i]
      xx <- 294+(i-1)*109
      X <- function(u)tr(log2(u),c(1,5.67),c(xx,xx+68))
      C(xx+32,34,paste0(lab[i],"  (",if(i==1)"47"else"141",")"),7.17,co,TRUE)
      R(xx+102,34,"\u0394",7.07,grey,TRUE)
      for(k in c(2,5,10,20,50))L(X(k),41,X(k),126,rule,.59)
      for(j in 1:5){
        r <- take(z$detect,cc,paste0("d_",genes[j]))
        p <- y[j]
        L(xx,p,xx+68,p,rule,.56)
        L(X(r$H),p-2.55,X(r$T),p+2.55,co,1.42)
        pt(X(r$H),p-2.55,1.98,white,co,1.03)
        dia(X(r$T),p+2.55,2.68,co)
        R(xx+101,p,paste0(pm(r$avg,2),if(r$q<.05)"*"else""),7.06,co,r$q<.05)
      }
      C(X(c(2,5,10,20,50)),132,c(2,5,10,20,50),6.64,grey)
    }
    C(387,148,"Mean share of cells or nuclei with detectable RNA (%)",6.99,grey,TRUE)
  }
  # Exclusive intersections. Counts retain AD and control denominators.
  cS4 <- function(){
    titlep(4,169,"c","Zero counts in paired libraries",8.75)
    Tt(5,182,"Donors with a zero in",6.96,grey)
    key(86,182,teal,"ADAM",6.88);key(117,182,ink,"Both",6.88);key(143,182,blue,"Homeo",6.89)
    for(i in 1:2){
      cc <- prep[i];co <- prepc[i];x <- 31+76*(i-1)
      C(x+34,195,lab[cc],7.35,co,TRUE)
      L(x,200,x+68,200,co,1)
      for(j in 1:2){
        r <- subset(z$zeros,cohort==cc & diagnosis==dx0[j])
        xx <- x+16.5+35*(j-1)
        C(xx,207,paste0(if(j==1)"AD "else"Ctrl ",r$n[1]),6.8,ink,TRUE)
        for(k in 1:3){
          g <- c("HAAO","QPRT","NAMPT")[k]
          d <- subset(r,gene==g); y <- 239+(k-1)*28.5
          if(i==1&&j==1)Tt(4,y-7,g,6.71,ink,TRUE,it=TRUE)
          nn <- c(d$zero_T-d$zero_both,d$zero_both,d$zero_H-d$zero_both)
          col <- c(teal,ink,blue)
          xx0 <- xx+c(-10,0,10)
          L(xx-14.5,y-4,xx+14.5,y-4,mute,.58)
          for(h in 1:3){
            v <- nn[h]
            if(v>0)bar(xx0[h]-3.72,y-4-v*1.22,7.44,1.22*v,col[h])
            C(xx0[h],y+.9,v,6.74,if(v)col[h]else mute,v>0)
          }
        }
      }
    }
    Tt(5,310,"Bars count donors in exclusive categories",6.72,grey)
  }
  dS4 <- function(){
    titlep(184,169,"d","Depth matching",8.81)
    Tt(185,182,"ADAM \u2212 Homeo (CPM)",6.96,grey)
    for(i in 1:2){
      cc <- prep[i]; co <- prepc[i]; x <- c(261,316)[i]
      g <- subset(z$depthTests,cohort==cc)
      C(x,195,paste0(lab[i]," ",g$n[1]),6.87,co,TRUE)
      for(k in 1:4){
        r <- take(z$depth,cc,measures[k])
        y <- 207+10.7*(k-1)
        if(i==1)Tt(185,y,measures[k],6.99,ink,TRUE,it=k!=3)
        C(x,y,pm(r$avg,2),7.09,if(k==4)rust else teal,TRUE)
      }
    }
    L(185,200,340,200);L(185,245,340,245)
    Tt(185,252,"Joint Holm P",6.93,ink,TRUE)
    R(340,252,"8 tests",6.77,grey)
    X <- function(p)tr(log10(p),c(-5,0),c(222,306))
    for(k in c(1e-5,.001,1))L(X(k),260,X(k),300,rule,.62)
    Tt(185,c(268,290),c("Mean","Strict"),6.98,ink,TRUE)
    for(i in 1:2){
      a <- subset(z$depthTests,cohort==prep[i]);cl <- prepc[i]
      for(j in 1:2){
        yy <- 264+(j-1)*22+(i-1)*8
        p <- a$Holm[j]
        L(X(p),yy,X(1),yy,tint(cl,.55),2.5)
        pt(X(p),yy,1.99,cl)
        R(340,yy,fmtq(p),6.71,cl,p<.05)
      }
    }
    L(X(.05),260,X(.05),300,grey,.82,"32")
    C(X(c(1e-5,.001,.05,1)),308.1,c("10\u207b\u2075","0.001","0.05","1"),6.41,grey)
  }
  eS4 <- function(){
    titlep(351,169,"e","Alternative state",8.78)
    Tt(352,182,"\u0394B versus Homeo (log\u2082 units)",6.92,grey)
    key(352,194.2,blue,"FreshMG",6.9);key(421,194.2,violet,"PsychAD",6.9)
    R(505,194.2,"Mean",6.72,grey,TRUE)
    X <- function(q)tr(q,c(0,4),c(396,475))
    for(k in 0:4)L(X(k),201,X(k),249,rule,.64)
    C(X(0:4),254.5,0:4,6.6,grey)
    for(k in 1:2){
      Tt(352,211+(k-1)*26,c("ADAM","Adapt")[k],7.01,ink,TRUE)
      for(i in 1:2){
        cc <- prep[i];co <- prepc[i]
        a <- take(if(k==1)z$ad else subset(z$other,target=="Adapt"),cc,"B")
        y <- 206.8+(i-1)*9.4+(k-1)*26
        R(392,y,paste0("n=",a$n),6.47,co,TRUE)
        L(X(a$lo),y,X(a$hi),y,co,1.31)
        L(X(c(a$lo,a$hi)),y-2,X(c(a$lo,a$hi)),y+2,co,.92)
        pt(X(a$avg),y,2.17,co)
        R(505,y,pm(a$avg,2),6.89,co,TRUE)
      }
    }
    L(352,262,505,262)
    Tt(352,270,"Adapt \u2212 Homeo",6.94,ink,TRUE)
    R(505,270,"CPM",6.85,grey)
    Tt(352,c(292,305),lab[1:2],6.93,prepc,TRUE)
    for(k in 1:2){
      xx <- c(452,504)[k]
      R(xx,281,c("\u0394D","\u0394NAMPT")[k],6.85,grey,TRUE)
      for(i in 1:2)R(xx,292+(i-1)*13,pm(take(subset(z$other,target=="Adapt"),prep[i],c("D","NAMPT")[k])$avg,2),7,c(teal,rust)[k],TRUE)
    }
  }

  # Exact signed differences. Ranks are internal to each source.
  fS4 <- function(){
    titlep(4,329,"f","External donors",8.9)
    Tt(5,342,"Marker-defined states",6.96,grey)
    R(159,342,"AD or high ADNC",6.78,grey)
    X <- function(q)tr(q,c(-6.3,6.3),c(12,151))
    for(k in 1:3){
      cc <- c("DLPFC","MTG","GSE204702")[k]
      a <- external(cc);cl <- groupcol[k]
      m <- take(z$markerMeans,cc,"B")
      y <- 353+(k-1)*37
      Tt(5,y,paste0(cc,"    n = ",m$n),7.01,cl,TRUE)
      R(159,y,paste("Mean",pm(m$avg,2)),7.03,cl,TRUE)
      for(j in seq(-6,6,3))L(X(j),y+6,X(j),y+29,if(j==0)ink else rule,.62,if(j==0)"32"else 1)
      L(X(-6),y+15.4,X(6),y+15.4,rule,.55)
      sy <- y+15.4+a$offset_pt
      pt(X(a$B),sy,1.58,shade(cl,.91),white,.3)
      dia(X(m$avg),y+27.5,2.47,ink)
    }
    C(X(seq(-6,6,3)),462,dx(seq(-6,6,3)),6.59,grey)
    Tt(5,473,"\u0394B (log\u2082 units)",6.91,grey,TRUE)
    dia(108,473,2.47,ink);Tt(114,473,"Mean",6.9,ink,TRUE)
  }
  # A two-axis coefficient plot for each outcome. Segments are marginal
  # HC3 intervals, never a joint confidence region or a pooled model.
  gS4 <- function(){
    titlep(171,329,"g","Diagnosis-by-state interactions",8.95)
    R(505,329,"BH q = 0.917\u20130.927",7.34,ink,TRUE)
    Tt(172,342,"Adjusted AD \u2212 control in paired differences",7.1,grey)
    R(505,342,"Marginal 95% HC3 intervals",6.96,grey)
    for(k in 1:5){
      g <- measures[k]
      a <- take(z$inter,prep[1],g);b <- take(z$inter,prep[2],g)
      lim <- c(13,13,13,80,2)[k]
      x <- 203+67.2*(k-1)
      C(x,355,g,7.62,ink,TRUE,it=k%in%c(1,2,4))
      X <- function(q)x+26*q/lim
      Y <- function(q)389-26*q/lim
      sq(x,389,52,"#F6F9FA",rule,.56)
      L(X(-lim),389,X(lim),389,mute,.78,"31")
      L(x,Y(-lim),x,Y(lim),mute,.78,"31")
      pt(x,389,1.58,white,grey,.82)
      L(X(a$lo),Y(b$beta),X(a$hi),Y(b$beta),blue,1.46)
      L(X(c(a$lo,a$hi)),Y(b$beta)-2.1,X(c(a$lo,a$hi)),Y(b$beta)+2.1,blue,.98)
      L(X(a$beta),Y(b$lo),X(a$beta),Y(b$hi),violet,1.46)
      L(X(a$beta)-2.1,Y(c(b$lo,b$hi)),X(a$beta)+2.1,Y(c(b$lo,b$hi)),violet,.98)
      pt(X(a$beta),Y(b$beta),2.16,ink,white,.47)
      C(x,421.8,paste0("\u00b1",lim,if(k<5)" CPM"else" log\u2082"),6.83,grey)
      C(x,434,pm(a$beta,if(k==5)3 else 2),7.18,blue,TRUE)
      C(x,444.8,pm(b$beta,if(k==5)3 else 2),7.18,violet,TRUE)
    }
    L(172,452,505,452)
    L(173,462,187,462,blue,1.55);pt(180,462,1.91,blue)
    Tt(192,462,"FreshMG    x axis, n = 69",7,blue,TRUE)
    L(319,456.5,319,467.5,violet,1.55);pt(319,462,1.91,violet)
    Tt(326,462,"PsychAD    y axis, n = 163",7,violet,TRUE)
    pt(174.9,474,1.89,white,grey,.92)
    Tt(182,474,"Zero on both axes",6.83,grey)
    R(505,474,"Positive rightwards and upwards",6.86,grey)
  }
  figS4 <- function(){
    aS4();bS4();cS4();dS4();eS4();fS4();gS4()
    L(4,c(158,318.5),506,c(158,318.5))
    L(252,4,252,153);L(179,163,179,314);L(346,163,346,314)
    L(165,324,165,477)
  }



  # 5. Files for each figure and independent machine-readable extracts.
  write_table <- function(x,name,directory=audit){
    write.csv(x,file.path(directory,paste0(name,".csv")),row.names=FALSE,
              fileEncoding="UTF-8",na="NA")
  }
  publish_data <- function(){
    dat <- path_new(file.path(out,"SourceData"))
    save_panel <- function(df,tag) write_table(df,tag,dat)
    for(k in names(z))save_panel(z[[k]],data_key[k])
    save_plotdata()
    write_table(data.frame(object=names(z),filename=paste0(unname(data_key[names(z)]),".csv"),rows=vapply(z,nrow,integer(1))),"Panel_files")
    file.copy(file.path(inp,c("Panel_sources.csv","Freeze.txt")),audit)
    write_table(data.frame(figure=c("Figure4","FigureS4"),width_mm=180,height_mm=170,
         ratio="18:17",width_png=round(180*300/25.4),height_png=round(170*300/25.4),
         width_tif=round(180*600/25.4),height_tif=round(170*600/25.4),font_requested=fontname),"Dimensions")
  }
  export_plate <- function(name,fun,ext) {
    fn <- file.path(figs,paste0(name,switch(ext,png="_300dpi.png",tiff="_600dpi.tiff",pdf=".pdf",svg=".svg")))
    cat("Drawing",basename(fn),"\n")
    switch(ext,
       pdf = cairo_pdf(fn,width=W/72,height=H/72,family=fontname,bg=white,fallback_resolution=600),
       svg = svg(fn,width=W/72,height=H/72,family=fontname,bg=white,onefile=TRUE),
       png = png(fn,width=round(W/72*300),height=round(H/72*300),res=300,type="cairo",bg=white),
       tiff = tiff(fn,width=round(W/72*600),height=round(H/72*600),res=600,
                         type="cairo",compression="lzw",bg=white))
    tryCatch({
       grid.newpage()
       fun()
    },finally=dev.off())
    verify(paste("Rendered",basename(fn)),file.exists(fn) && file.size(fn)>10000)
  }
  make_figures <- function(){
    verify("18:17 trim",abs(W/H-18/17)<1e-12)
    for(ext in c("pdf","png","tiff","svg")){
      export_plate("Figure4",fig4,ext)
      export_plate("FigureS4",figS4,ext)
    }
  }


  # 6. Portable Word reconstruction. The only attached template is a set
  # of OOXML text/layout parts with the two plate images removed. No
  # PowerShell, Office, Pandoc, R package or external zip program needed.
  readbytes <- function(fn) readBin(fn,"raw",n=file.size(fn))
  # Write a standard ZIP32 file using the native gzip stream's compressed
  # data and integrity trailer. This is only for the small Office package.
  make_docx <- function(base,target) {
    files <- list.files(base,recursive=TRUE,all.files=TRUE,include.dirs=FALSE)
    stopifnot(length(files)<1000,all(c("[Content_Types].xml","_rels/.rels",
                 "word/document.xml","word/media/image1.png","word/media/image2.png")%in%files))
    u16 <- function(n) as.raw(c(n%%256,n%/%256))
    u32 <- function(n) c(u16(n%%65536),u16(n%/%65536))
    tmp <- tempfile()
    on.exit(unlink(tmp),add=TRUE)
    output <- file(target,open="wb")
    on.exit(close(output),add=TRUE)
    cent <- raw()
    off <- 0L
    for(n in files){
      v <- readbytes(file.path(base,n))
      gf <- gzfile(tmp,"wb",compression=6)
      writeBin(v,gf)
      close(gf)
      gg <- readbytes(tmp)
      stopifnot(gg[4L]==as.raw(0L),gg[3L]==as.raw(8L))
      checksum <- gg[(length(gg)-7):(length(gg)-4)]
      stream <- gg[11L:(length(gg)-8L)]
      key <- charToRaw(enc2utf8(n))
      header <- c(u16(20),u16(2048),u16(8),u16(0),u16(23960),
                checksum,u32(length(stream)),u32(length(v)),u16(length(key)),u16(0))
      part <- c(as.raw(c(80,75,3,4)),header,key,stream)
      writeBin(part,output)
      cent <- c(cent,as.raw(c(80,75,1,2)),u16(20),header,u16(0),u16(0),
                  u16(0),u32(0),u32(off),key)
      off <- off+length(part)
    }
    writeBin(cent,output)
    writeBin(c(as.raw(c(80,75,5,6)),u16(0),u16(0),u16(length(files)),u16(length(files)),
       u32(length(cent)),u32(off),u16(0)),output)
    invisible(target)
  }
  make_word <- function(){
    ws <- tempfile("word_")
    dir.create(ws)
    on.exit(unlink(ws,recursive=TRUE),add=TRUE)
    unzip(file.path(inp,"Word_layout.zip"),exdir=ws)
    md <- path_new(file.path(ws,"word","media"))
    pngs <- file.path(figs,c("Figure4_300dpi.png","FigureS4_300dpi.png"))
    verify("Word media",file.copy(pngs,file.path(md,c("image1.png","image2.png"))))
    fn <- file.path(word,"AD9_Stage6_4_v2_Result4.docx")
    make_docx(ws,fn)
    fresh <- tempfile()
    dir.create(fresh)
    on.exit(unlink(fresh,recursive=TRUE),add=TRUE)
    unzip(fn,exdir=fresh)
    ff <- list.files(ws,all.files=TRUE,recursive=TRUE)
    verify("Every Word XML part and image survives ZIP verification",
        unname(tools::md5sum(file.path(ws,ff)))==unname(tools::md5sum(file.path(fresh,ff))))
  }
  # 7. Execute without changing the user's working directory or source data.
  run <- function(){
    inp <<- use_data()
    z <<- load_data()
    reconcile(z)
    publish_data()
    make_figures()
    make_word()
    write_table(checks,"Checks")
    writeLines(capture.output(sessionInfo()),file.path(audit,"SessionInfo.txt"))
    files <- list.files(out,recursive=TRUE)
    mt <- data.frame(file=files,md5=unname(tools::md5sum(file.path(out,files))))
    write_table(mt,"Generated_files")
    cat("\nCompleted",nrow(checks),"checks. Rebuilt figures, source tables and Word document.\n",out,"\n")
    invisible(out)
  }
  inp <- NULL
  z <- NULL


  index_hash <- "00b79781cf79486cf325cd620da36036"
  run()
})
