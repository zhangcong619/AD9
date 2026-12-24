# AD9  |  R source only  |  F2
# Local input directory: AD9_Stage6_2_v2/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage6_2_v2.zip
# Archive SHA-256: e8bb38b63ae6be83e086d006f3dda2fa64045ee533db1cb99b5fc46cc05974ee
# Original R SHA-256: 794c257edac11466c1ec686fdd7d49cdf39a168ec447eb3a0620aa3ac9de81fa
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9 Stage 6.2 v2   |   Frozen Result 2   |   Reproduction and art
# Place this file in E:/AD9/ and run
# source("E:/AD9/AD9_Stage6_2_v2.R", encoding="UTF-8")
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
  project <- file.path(root,"AD9_Stage6_2_v2")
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
  file_map <- c(
    flow="02_Sample_flow",five="06_AD_pairs",hot="07_Joint_shift",screen="08_Main_genes",
    pairs="03_Primary_pairs",means="05_Paired_AD",corr="16_Within_donor_change_correlation",
    tests="06_Opposite_tests",freq="07_Joint_directions",
    parts="13_Ratio_contributions",contrib="14_Contribution_means",
    comp="FigureS2c_components",pfc="Figure2b_PFC",des="FigureS2a_design",
    spec="FigureS2a_specifications",boot="FigureS2b_resampling",bootall="PFC_all_state_bootstrap",
    eligible="FigureS1d_external",regional="Figure2cd_ordered_donors",scores="Figure2cd_regional_scores",
    ref="01_Sun_reference",counts="Regional_inputs",ages="FigureS2d_ages_plotted",rng="FigureS2d_age",
    primary="Figure2e_primary_estimates",adjusted="FigureS2e_adjusted_estimates",
    ranks="Figure2e_BH_ranks",hc="Regional_HC3_verification",pathology="FigureS2g_rank_statistics")
  data_key <- setNames(c(
    "2a_sample_flow","2a_paired_CPM","2a_Hotelling","2a_gene_tests",
    "2bc_donor_pairs","2bc_paired_means","2bc_rank_associations",
    "2d_joint_means","2d_cooccurrence","2e_donor_contributions","2e_average_contributions",
    "S2a_components","S2a_contrasts","S2b_options","S2b_specifications",
    "S2c_summary","S2c_all_components","S2de_selection","S2de_paired_scores","S2de_regional_scores",
    "S2de_reference","S2de_input_counts","S2f_donor_ages","S2f_range_summary","S2g_primary",
    "S2g_age_sex","S2h_BH","S2g_HC3_archive","T2_pathology_ranks"),names(file_map))
  prep <- c("Fresh","Frozen")
  study <- c("GSE148822","GSE160936")
  regs <- list(c("OC","OTC"),c("SSC","EC"))
  genes <- c("KYNU","HAAO","QPRT","KMO","AFMID")
  load_data <- function(){
    z <- lapply(file_map,function(nm)read.csv(file.path(inp,paste0(nm,".csv")),
        stringsAsFactors=FALSE,check.names=FALSE,fileEncoding="UTF-8-BOM",
        na.strings=c("NA","")))
    for(nm in c("regional","ages"))z[[nm]]$label <- sprintf("%02d",as.integer(z[[nm]]$label))
    z
  }
  # All checks reproduce frozen identities only. There is no model search,
  # new classification, donor sampling, bandwidth selection or new outcome.
  reconcile <- function(z) {
    matchq <- function(x,y) all(is.finite(x+y)) && all(abs(x-y)<1e-9*pmax(abs(y),1e-22))
    chk <- function(name,b)verify(name,b)
    a <- z$five
    b <- z$pairs
    chk("Source denominators in FreshMG and PsychAD",all(z$flow$diagnosis=="Alzheimer disease") &&
       all(tapply(z$flow$donors,z$flow$cohort,sum)[prep]==c(58,425)))
    k <- match(a$id,b$id)
    chk("Same AD pairs across the two archives",!anyNA(k) && !anyDuplicated(a$id) &&
      !anyDuplicated(b$id) && nrow(b)==188 && all(table(a$cohort)==c(47,141)) &&
      all(a$cohort==b$cohort[k]) && all(b$diagnosis=="Alzheimer disease") &&
      all(a$diagnosis==b$diagnosis[k]))
    chk("Reference, target and 20-cell minimum",
        all(a$target=="ADAM" & a$reference=="Homeo" & b$target=="ADAM" & b$reference=="Homeo") &&
        min(c(a$H_n,a$T_n,b$H_n,b$T_n))>=20)
    for(nm in c("H_n","T_n","H_lib","T_lib","H_HAAO","T_HAAO","H_QPRT","T_QPRT"))
        chk(paste("Cross-archive identity",nm),close_to(a[[nm]],b[[nm]][k]))
    for(u in c("H_","T_")){
      x <- function(g)b[[paste0(u,g)]]
      chk(paste("D and B within state",u),close_to(x("D"),(x("HAAO")+x("QPRT"))/2)&&
        close_to(x("B"),log2((1+x("NAMPT"))/(1+x("D")))))
    }
    for(i in 1:2){
      d <- list(a,b)[[i]]
      r <- list(z$screen,z$means)[[i]]
      chk(paste("Gene family",i),nrow(r)==10 && matchq(p.adjust(r$p,"BH"),r$q))
      for(j in seq_len(nrow(r))){
        g <- r$metric[j]
        dat <- d[d$cohort==r$cohort[j],]
        v <- dat[[g]]
        h <- dat[[paste0("H_",g)]]
        t <- dat[[paste0("T_",g)]]
        chk(paste("Paired signs, mean, t test",i,r$cohort[j],g),
          close_to(t-h,v) && close_to(mean(v),r$avg[j]) && length(v)==r$n[j] &&
          sum(v>1e-9)==r$up[j] && sum(v< -1e-9)==r$down[j] && sum(abs(v)<=1e-9)==r$ties[j] &&
          matchq(2*stats::pt(-abs(mean(v)/sd(v))*sqrt(length(v)),df=length(v)-1),r$p[j]))
      }
    }
    chk("Joint five-gene BH",matchq(p.adjust(z$hot$p,"BH"),z$hot$q))
    for(cc in prep){
      m <- as.matrix(a[a$cohort==cc,genes])
      t <- z$hot[z$hot$cohort==cc,]
      n <- nrow(m)
      T2 <- n*drop(crossprod(colMeans(m),solve(cov(m),colMeans(m))))
      chk(paste("Frozen Hotelling T2",cc),close_to(T2,t$T2) &&
        matchq(pf(T2*(n-5)/(5*(n-1)),5,n-5,lower.tail=FALSE),t$p))
      v <- b[b$cohort==cc,]
      chk(paste("Marker groups have room in both axes",cc),
        all(v$D> -40 & v$D<30 & v$NAMPT> -48 & v$NAMPT<600))
      for(i in 1:2){
        x <- z$freq[z$freq$cohort==cc & z$freq$test==c("branch","strict")[i],]
        lower <- if(i==1)v$D<0 else v$HAAO<0 & v$QPRT<0
        higher <- v$NAMPT>0
        chk(paste("Exact counts, expectation and Fisher P",cc,x$test),
           close_to(as.numeric(binom.test(x$joint,n)$conf.int),c(x$low,x$high)) &&
           sum(lower & higher)==x$joint && sum(lower)==x$denovo_down &&
           sum(higher)==x$salvage_up && close_to(sum(lower)*mean(higher),x$expected) &&
           matchq(fisher.test(table(lower,higher))$p.value,x$p))
        u <- z$tests[z$tests$cohort==cc & z$tests$test==c("D vs S","H and Q vs S")[i],]
        ps <- sapply(if(i==1)list(v$D,-v$NAMPT)else list(v$HAAO,v$QPRT,-v$NAMPT),
            function(x)stats::pt(mean(x)/sd(x)*sqrt(n),n-1))
        chk(paste("Two directions for intersection test",cc,i),
            matchq(u$forward,max(ps)) && close_to(max(1-ps),u$reverse) &&
            matchq(u$p,min(1,2*min(u$forward,u$reverse))))
      }
      # Verify the six already reported standardized rank slopes and HC3 SEs.
      adj <- cbind(1,log2(v$T_lib),log2(v$H_lib),model.matrix(~bank,v)[,-1,drop=FALSE])
      resrank <- function(q) drop(scale(qr.resid(qr(adj),rank(q))))
      y <- resrank(v$NAMPT)
      for(g in c("HAAO","QPRT","D")){
        xx <- cbind(1,resrank(v[[g]]),adj[,-1,drop=FALSE])
        Wgt <- solve(crossprod(xx),t(xx))
        coef0 <- Wgt%*%y
        lev <- colSums(t(xx)*Wgt)
        err <- drop(y-xx%*%coef0)*Wgt[2,]/(1-lev)
        se0 <- sqrt(sum(err^2))
        rr <- subset(z$corr,cohort==cc & gene==g)
        chk(paste("Archived partial rank and HC3 precision",cc,g),
            close_to(coef0[2],rr$beta) && close_to(se0,rr$se) &&
            close_to(2*stats::pt(-abs(coef0[2]/se0),n-ncol(xx)),rr$p))
      }
      cp <- z$contrib[z$contrib$cohort==cc,]
      w <- z$parts[match(v$id,z$parts$id),]
      chk(paste("Log-ratio identity",cc),close_to(w$S_log,log2((v$T_NAMPT+1)/(v$H_NAMPT+1))) &&
         close_to(w$negative_D_log,-w$D_log) && close_to(w$S_log-w$D_log,v$B) &&
         close_to(colMeans(w[cp$metric]),cp$avg) &&
         close_to(cp$avg[cp$metric=="B"],mean(v$B)))
    }
    chk("Holm across four mean tests",matchq(p.adjust(z$tests$p,"holm"),z$tests$Holm))
    chk("BH across four co-occurrence tests",matchq(p.adjust(z$freq$p,"BH"),z$freq$q))
    chk("BH across six rank association tests",matchq(p.adjust(z$corr$p,"BH"),z$corr$q))
    chk("Frozen joint directions",all(z$freq$joint==c(40,33,74,41)) && all(z$freq$n==c(47,47,141,141)))
    # S2 is a separate diagnostic and regional question.
    u <- z$comp
    chk("ROSMAP components and planned family size",
       all(u$term==c("M3","M4","M1")) && close_to(u$beta[c(1,3)]-u$beta[2],z$pfc$beta[1:2]) &&
       close_to(p.adjust(u$p,"BH",n=4),u$q) && all(z$pfc$q[1:2]==1))
    s <- z$spec
    chk("Seven models and their group denominators",nrow(s)==14 && nrow(z$des)==7 &&
       all(s$n==rep(z$des$n,each=2)) && all(s$analysis==rep(z$des$analysis,each=2)) &&
       all(s$n==s$nonAD+s$earlyAD+s$lateAD) && all(s$lo<0 & s$hi>0) &&
       close_to(s$beta[1:2],z$pfc$beta[1:2]))
    chk("HC3 interval endpoints",close_to(s$lo,s$beta-qt(.975,s$df)*s$se) &&
       close_to(s$hi,s$beta+qt(.975,s$df)*s$se))
    w <- z$boot
    chk("Only archived bootstrap and deletion summaries",all(w$resamples==5000 & w$valid==5000 &
         w$loo_n==378 & w$boot_lo<0 & w$boot_hi>0) && close_to(w$estimate,z$pfc$beta[1:2]) &&
         all(sapply(c("boot_lo","boot_hi","boot_median","loo_min","loo_max"),function(a)
           close_to(w[[a]],z$bootall[[a]][match(w$term,z$bootall$term)]))))
    e <- z$regional
    chk("Donor and age alignment",nrow(e)==27 && !anyDuplicated(e$id) &&
        all(e$label==z$ages$label & e$group==z$ages$group & e$series==z$ages$series) &&
        all(table(e$series)==c(15,12)) && all(z$eligible$model_samples==c(30,24)))
    chk("54 paired regional libraries",nrow(z$counts)==54 && nrow(z$scores)==54 &&
       !any(z$counts$pathology_group=="CTR+") && all(z$ref$n_nonAD==194))
    for(j in 1:2){
      count <- subset(z$counts,accession==study[j])
      ref <- z$ref
      eff <- count$library*count$TMM
      prior <- 2*eff/mean(eff)
      mat <- log2(1e6*(as.matrix(count[,ref$variable[1:4]])+prior)/(eff+2*prior))
      mat <- sweep(sweep(mat,2,ref$center[1:4],"-"),2,ref$sd[1:4],"/")
      idx <- match(paste(count$donor_id,count$region_code),paste(z$scores$id,z$scores$region))
      t <- z$scores[idx,]
      chk(paste(study[j],"TMM and fixed reference scores"),!anyNA(idx) &&
         close_to(t$M3,(rowMeans(mat[,1:2])-ref$center[5])/ref$sd[5]) &&
         close_to(t$M4,mat[,3]) && close_to(t$M1,mat[,4]) &&
         close_to(t$D34,t$M3-t$M4) && close_to(t$D14,t$M1-t$M4))
      ai <- which(e$series==study[j])
      ages <- z$ages[ai,]
      for(g in c("AD","Control")){
        aa <- ages$age[ages$group==g]
        rr <- subset(z$rng,accession==study[j] & group==g)
        chk(paste(study[j],g,"age support"),length(aa)==rr$donors &&
          all(range(aa)==c(rr$age_min,rr$age_max)) && median(aa)==rr$age_median)
      }
      for(term in c("D34","D14")){
        vals <- function(k)t[[term]][match(paste(e$id[ai],regs[[j]][k]),paste(t$id,t$region))]
        chk(paste(study[j],term,"A, B and paired differences"),
          close_to(vals(1),e[[paste0(term,"_A")]][ai]) && close_to(vals(2),e[[paste0(term,"_B")]][ai]) &&
          close_to(vals(2)-vals(1),e[[term]][ai]))
      }
    }
    key <- function(t) paste(t$accession,t$comparison,t$term,t$model)
    for(tab in list(z$primary,z$adjusted)){
      ij <- match(key(tab),key(z$hc))
      chk(paste("Archived HC3 coefficients and uncertainty",tab$model[1]),!anyNA(ij) && length(ij)==12 &&
        all(sapply(c("beta","lo","hi","p","se"),function(k)close_to(tab[[k]],z$hc[[k]][ij]))))
    }
    chk("Regional 12-test corrections",close_to(p.adjust(z$primary$p,"BH"),z$primary$q12) &&
        close_to(p.adjust(z$adjusted$p,"BH"),z$adjusted$q_sensitivity) &&
        close_to(sort(z$primary$p),z$ranks$p) && all(z$adjusted$lo<0 & z$adjusted$hi>0))
    chk("Strongest regional signal",round(min(z$primary$q12),3)==.278 &&
        round(z$ranks$beta[1],3)==-.936 && z$ranks$comparison[1]=="OTC_minus_OC")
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



  pformat <- function(p) {
    vapply(p,function(v) {
      if(v<.001) {
        exp <- floor(log10(v))
        paste0(sprintf("%.2f",v/10^exp),"\u00d710",chartr("-0123456789",
           "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079",as.character(exp)))
      } else if(v<.01)sprintf("%.5f",v) else if(v<.1)sprintf("%.4f",v) else sprintf("%.3f",v)
    },character(1),USE.NAMES=FALSE)
  }
  nameset <- c("FreshMG","PsychAD")

  # Figure 2. No fitted density, random jitter, clipping or pooling.
  prepcol <- c(blue,teal)
  # A fixed-width frequency profile on a common display scale. Connect the
  # bin centres and close at empty neighbouring bins. For the paired mean
  # and its uncertainty the transform is applied only after estimation.
  bins <- function(v) {
    breaks <- (-13:15)*.5
    i <- findInterval(asinh(v/3),breaks)
    stopifnot(min(i)>1L,max(i)<length(breaks)-1L)
    data.frame(mid=breaks[-1]-.25,freq=tabulate(i,length(breaks)-1)/length(v))
  }
  screen <- function(){
    titlep(4,8,"a","Paired expression of five kynurenine pathway genes",9.05)
    R(505,8,"\u0394 = ADAM \u2212 Homeo",7.86,grey,TRUE)
    for(j in 1:2){
      x <- c(5,122)[j]; col <- prepcol[j]
      bar(x,17,5.3,5.3,col)
      h <- subset(z$hot,cohort==prep[j])
      Tt(x+8.4,19.7,paste0(nameset[j],if(j==1)" cells"else" nuclei","  (n = ",h$n,")"),7.42,col,TRUE)
    }
    L(243,19.7,259,19.7,ink,1.22);pt(251,19.7,1.7,ink,white,.64)
    Tt(263,19.7,"Mean and 95% CI",7.02,grey)
    L(352,19.7,369,19.7,grey,.88);L(c(352,369),17,c(352,369),22.4,grey,.98)
    Tt(374,19.7,"10% of donors per bin",7.02,grey)
    xx <- 90+92*(0:4)
    Y <- function(w)tr(w,c(-5.35,6.65),c(121,37.5))
    ty <- c(-100,-20,-5,0,5,20,100,400)
    C(8,80,"Paired \u0394  (CPM)",7.48,grey,TRUE,rot=90)
    R(37,Y(asinh(ty/3)),dx(ty),6.9,grey)
    for(i in 1:5){
      x <- xx[i]; g <- genes[i]
      C(x,31,g,8.46,if(g%in%c("HAAO","QPRT"))sea else ink,TRUE,TRUE)
      L(x-44,Y(asinh(ty/3)),x+44,Y(asinh(ty/3)),rule,.54)
      L(x-44,Y(0),x+44,Y(0),grey,.97,"42")
      for(j in 1:2){
        d <- subset(z$five,cohort==prep[j])[[g]]
        a <- subset(z$screen,cohort==prep[j] & metric==g)
        f <- bins(d)
        co <- prepcol[j]; side <- c(-1,1)[j]
        dd <- which(f$freq>0); idx <- (min(dd)-1):(max(dd)+1)
        xx0 <- x+side*1.4
        # Visually join adjacent bin centres using a monotonic cubic
        # easing curve. Width at each centre is its actual donor share.
        t0 <- seq(0,1,length.out=16)
        mix <- function(p,u)as.vector(outer(1-u,head(p,-1))+outer(u,tail(p,-1)))
        level <- Y(mix(f$mid[idx],t0))
        end <- xx0+side*170*mix(f$freq[idx],t0^2*(3-2*t0))
        poly(c(xx0,end,xx0),c(level[1],level,tail(level,1)),shade(co,.40))
        pl(end,level,co,1.05)
        # A rug flanking each profile preserves the original donor locations.
        rug <- Y(asinh(d/3)); xr <- x+side*41.6
        L(xr,rug,xr+side*2.7,rug,shade(co,.5),.77)
        u <- x+side*6.3
        ci <- Y(asinh(c(a$lo,a$hi)/3)); y0 <- Y(asinh(a$avg/3))
        L(u,ci[1],u,ci[2],white,2.86)
        L(u,ci[1],u,ci[2],ink,1.46)
        L(u-1.65,ci,u+1.65,ci,ink,.96)
        pt(u,y0,1.48,ink,white,.56)
        C(x+side*21.4,130,pm(a$avg,2),7.28,co,TRUE)
        C(x+side*21.4,141.9,pformat(a$q),6.84,if(a$q<.05)ink else grey,a$q<.05)
      }
      L(x,Y(-5.15),x,Y(6.45),rule,.7)
    }
    Tt(4,130,"Mean \u0394",7.06,grey,TRUE)
    Tt(4,141.9,"BH q",7.12,grey,TRUE)
    L(4,149,506,149,rule,.75)
    Tt(5,155.6,"Five-gene test",7.04,ink,TRUE)
    Tt(67,155.6,paste0("FreshMG   q = ",pformat(z$hot$q[1])),7.05,blue,TRUE)
    Tt(180,155.6,paste0("PsychAD   q = ",pformat(z$hot$q[2])),7.05,sea,TRUE)
    R(505,155.6,"Outer ticks mark individual donors",7,grey)
  }
  # Both panels use identical, monotone, zero-preserving axes. Each symbol
  # is plotted at the original paired value, without jitter or displacement.
  branchplot <- function(j){
    dx0 <- 254*(j-1); cc <- prep[j]
    v <- subset(z$pairs,cohort==cc)
    fr <- subset(z$freq,cohort==cc)
    h <- subset(z$corr,cohort==cc & gene=="D")
    titlep(dx0+4,174,c("b","c")[j],paste0(nameset[j],"   (",nrow(v)," donors)"),8.97)
    R(dx0+250,174,paste0("Partial rank  r = ",pm(h$beta)),7.03,grey,TRUE)
    x0 <- dx0+30; x1 <- dx0+246
    y0 <- 195; y1 <- 283.4
    X <- function(a)tr(asinh(a/7),asinh(c(-43,33)/7),c(x0,x1))
    Y <- function(a)tr(asinh(a/12),asinh(c(-47,695)/12),c(y1,y0))
    tx <- c(-40,-20,-10,-5,0,5,10,20,30)
    ty <- c(-40,-15,0,15,50,150,500)
    bar(x0,y0,X(0)-x0,Y(0)-y0,"#E3F3F0")
    L(X(tx),y0,X(tx),y1,"#D7E3E8",.57)
    L(x0,Y(ty),x1,Y(ty),"#D7E3E8",.57)
    L(x0,y1,x1,y1,grey,.79)
    L(x0,y0,x0,y1,grey,.79)
    L(x0,Y(0),x1,Y(0),ink,1.07,"42")
    L(X(0),y0,X(0),y1,ink,1.07,"42")
    C(X(tx),291.2,dx(tx),6.98,grey)
    R(x0-3.4,Y(ty),dx(ty),6.86,grey)
    C(dx0+7.8,239,"\u0394NAMPT  (CPM)",7.12,grey,TRUE,rot=90)
    C(dx0+139,302,"\u0394D  (CPM)",7.24,grey,TRUE)
    meanOK <- v$D<0 & v$NAMPT>0
    strict <- meanOK & v$HAAO<0 & v$QPRT<0
    x <- X(v$D); y <- Y(v$NAMPT)
    sz <- if(j==1)2.44 else 1.86
    # The marginal ticks retain donor positions even where symbols overlap.
    col <- ifelse(strict,teal,ifelse(meanOK,rust,grey))
    L(x,y0-3.05,x,y0-.45,shade(col,.68),.88)
    L(x1+.5,y,x1+3.05,y,shade(col,.68),.88)
    pt(x[!meanOK],y[!meanOK],sz*.82,white,"#627C90",1.03)
    pt(x[strict],y[strict],sz,shade(teal,.88),white,.79)
    for(i in which(meanOK & !strict)){
       dia(x[i],y[i],sz*1.43,white);dia(x[i],y[i],sz*1.23,rust)
    }
    Tt(dx0+5,185.1,paste0("Mean rule   ",fr$joint[1],"/",fr$n[1]),7.24,grey,TRUE)
    R(dx0+250,185.1,paste0("Strict rule   ",fr$joint[2],"/",fr$n[2],"   (",sprintf("%.1f%%",100*fr$fraction[2]),")"),7.48,sea,TRUE)
  }
  # Four mosaics. Within each block the horizontal axis indicates the
  # decrease criterion; the vertical split shows NAMPT positivity. A
  # dashed cut across the whole width marks the unconditional proportion.
  mosaics <- function(){
    titlep(4,333,"d","Co-occurrence within donors",8.68)
    C(102,345,"FreshMG",7.53,blue,TRUE);C(202,345,"PsychAD",7.53,sea,TRUE)
    fq <- z$freq
    xx <- c(78.5,126,178.5,226)
    C(xx,356,rep(c("Mean","Strict"),2),7.06,ink,TRUE)
    y <- 364;w <- 43;hh0 <- 49
    Tt(4,381,"Observed",7.12,ink,TRUE)
    Tt(4,392,"joint count",7.04,sea,TRUE)
    for(i in 1:4){
      d <- fq[i,]; x <- xx[i]-w/2
      u <- w*d$denovo_down/d$n
      v1 <- hh0*d$joint/d$denovo_down
      v2 <- hh0*(d$salvage_up-d$joint)/(d$n-d$denovo_down)
      v <- hh0*d$salvage_up/d$n
      bar(x,y,w,hh0,"#E8EFF3",rule,.59)
      bar(x,y,u,hh0,"#AEC6D2")
      bar(x,y,u,v1,teal)
      bar(x+u,y,w-u,v2,"#7EC1B5")
      L(x+u,y,x+u,y+hh0,white,.82)
      L(x,y+v1,x+u,y+v1,white,.73)
      L(x+u,y+v2,x+w,y+v2,white,.73)
      L(x-1,y+v,x+w+1,y+v,white,2)
      L(x-1,y+v,x+w+1,y+v,ink,1.13,"32")
      C(x+u/2,y+v1/2,d$joint,8.09,white,TRUE)
      L(x,y+hh0+2,x+u,y+hh0+2,sea,1.85)
    }
    L(152,341,152,441,rule,.9)
    Tt(4,423,"Expected",7.0,grey,TRUE);C(xx,423,sprintf("%.1f",fq$expected),7.32,ink)
    Tt(4,434,"BH q",7.0,grey,TRUE);C(xx,434,pformat(fq$q),7.1,ifelse(fq$q<.05,sea,grey),fq$q<.05)
    L(5,445,17,445,sea,1.85); Tt(21,445,"Decrease criterion met",6.86,grey)
    L(130,445,142,445,ink,1.2,"32");Tt(146,445,"Independence",6.86,grey)
    bar(5,453,7,6,teal);Tt(16,456,"Both criteria",6.86,ink)
    bar(130,453,7,6,"#7EC1B5");Tt(141,456,"NAMPT only",6.86,ink)
    bar(5,465,7,6,"#AEC6D2");Tt(16,468,"Decrease only",6.86,ink)
    bar(130,465,7,6,"#E8EFF3",rule,.55);Tt(141,468,"Neither",6.86,ink)
  }
  # Each donor follows 0 -> numerator term -> total; the difference from
  # the middle to the right is the contribution of the denominator.
  paths <- function(){
    titlep(259,333,"e","Contributions to the expression ratio",8.65)
    C(382,346,"B = log\u2082[(NAMPT + 1) / (D + 1)]",7.43,ink,TRUE)
    Y <- function(z)tr(z,c(-5.55,5.55),c(429,364))
    ticks <- c(-5,-2.5,0,2.5,5)
    R(280,Y(ticks),dx(ticks),6.86,grey)
    C(262,397,"log\u2082 units",7.02,grey,TRUE,rot=90)
    for(j in 1:2){
      x <- c(288,331,374)+(j-1)*121
      a <- subset(z$parts,cohort==prep[j])
      s <- subset(z$contrib,cohort==prep[j])
      avg <- s$avg[match(c("S_log","D_log","B"),s$metric)]*c(1,-1,1)
      C(x[2],357,nameset[j],7.6,prepcol[j],TRUE)
      for(t in ticks)L(x[1]-3,Y(t),x[3]+5,Y(t),if(t==0)grey else rule,.71,if(t==0)"42"else 1)
      L(x,364,x,429,rule,.64)
      opacity <- c(.22,.115)[j]
      L(x[1],Y(0),x[2],Y(a$S_log),shade(rust,opacity),.78)
      L(x[2],Y(a$S_log),x[3],Y(a$B),shade(teal,opacity),.78)
      pt(x[3],Y(a$B),.75,shade(ink,.55))
      y <- Y(c(0,avg[1],avg[3]))
      pl(x,y,white,4.35)
      L(x[1:2],y[1:2],x[2:3],y[2:3],c(rust,teal),2.64)
      pt(x,y,2.16,c(ink,rust,ink),white,.85)
      C(x,436.7,c("0","N","\u0394B"),7.02,ink,TRUE)
      C(x[2]-38.4,447.9,paste0("N ",pm(avg[1])),6.84,rust,TRUE)
      C(x[2]-2.1,447.9,paste0("L ",pm(avg[2])),6.84,sea,TRUE)
      C(x[2]+37.4,447.9,paste0("\u0394B ",pm(avg[3])),6.84,ink,TRUE)
    }
    L(389,355,389,451,rule,.77)
    L(262,460,272,460,rust,2.53);Tt(276,460,"N = \u0394log\u2082(NAMPT + 1)",6.98,rust,TRUE)
    L(383,460,393,460,teal,2.53);Tt(397,460,"L = \u2212\u0394log\u2082(D + 1)",6.98,sea,TRUE)
    C(382,472,"Thin lines show donors. Thick lines show means.    \u0394B = N + L",6.72,grey)
  }
  fig2 <- function(){
    screen();L(4,163,506,163)
    branchplot(1);branchplot(2);L(255,169,255,304)
    bar(5,310,7,6,"#E3F3F0",teal,.52)
    Tt(15.5,313,"Lower D and higher NAMPT",7,ink)
    pt(118,313,2.33,teal);Tt(123,313,"Strict rule",7.0,sea,TRUE)
    dia(176,313,2.8,rust);Tt(182,313,"Mean only",7.0,rust,TRUE)
    pt(232,313,1.9,white,grey,1.03);Tt(237,313,"Other donors",7,grey)
    R(505,313,"D = (HAAO + QPRT) / 2",7.15,ink,TRUE)
    L(4,322,506,322);L(254,328,254,478)
    mosaics();paths()
  }



  # All-state ROSMAP and independent regional analyses use a different
  # definition from D in Figure 2. This plate uses only the archived scores.
  ss <- c(sea,blue)
  score <- c("D34","D14")
  ci_txt <- function(lo,hi,d=3)paste0("[",pm(lo,d),", ",pm(hi,d),"]")
  score_diagram <- function(){
    titlep(4,8,"a","ROSMAP expression scores",8.66)
    R(212,8,"378 donors",7.05,grey,TRUE)
    Tt(5,21,"lateAD \u2212 nonAD",7.1,grey,TRUE)
    R(212,21,"Adjusted differences",7.08,grey)
    y <- c(35,55,75);cy <- c(44.8,65.2)
    # Each score uses the same M4 subtraction. Lines denote arithmetic,
    # with fixed widths independent of the observed coefficients.
    for(i in 1:2){
      co <- ss[i];a <- z$pfc[i,]
      s <- seq(0,1,length.out=45); k <- s*s*(3-2*s)
      ys <- c(y[c(1,3)[i]],55)
      for(g in 1:2)pl(98+28*s,ys[g]+(cy[i]-ys[g])*k,if(g==1)co else grey,1.14)
      bar(127,cy[i]-9,86,18,tint(co,.08))
      Tt(130,cy[i]-3.85,score[i],7.43,co,TRUE)
      R(210,cy[i]-3.85,pm(a$beta),7.5,co,TRUE)
      Tt(130,cy[i]+4.39,paste0(c("M3","M1")[i]," \u2212 M4"),6.89,grey)
      R(210,cy[i]+4.39,sprintf("q = %.2f",a$q),6.86,grey)
    }
    for(i in 1:3){
      s <- z$comp[i,]
      bar(5,y[i]-8.8,92.5,17.6,light)
      Tt(7.3,y[i]-3.35,s$term,7.06,ink,TRUE)
      Tt(25,y[i]-3.35,c("KYNU, HAAO","QPRT","NAMPT")[i],6.92,ink,FALSE,it=TRUE)
      Tt(7.3,y[i]+4.2,pm(s$beta),7.04,ink,TRUE)
      R(94,y[i]+4.2,sprintf("q = %.3f",s$q),6.85,grey)
    }
    L(4,89,213,89)
  }
  # Point intervals are placed above a matched model specification matrix.
  specplot <- function(){
    titlep(224,8,"b","Sensitivity to model specification",8.72)
    pt(437,8,2.24,sea);Tt(442,8,"D34",7.08,sea,TRUE)
    dia(475,8,2.7,blue);Tt(480,8,"D14",7.08,blue,TRUE)
    xx <- seq(294,490,length.out=7)
    Y <- function(a)tr(a,c(-.88,.68),c(83,15.5))
    ticks <- c(-.8,-.4,0,.4)
    C(231,50,"lateAD \u2212 nonAD",7.1,grey,TRUE,rot=90)
    C(242,50,"95% HC3 CI",6.87,grey,rot=90)
    R(272,Y(ticks),dx(ticks),6.85,grey)
    bar(xx[1]-14,15,28,142,"#EEF4F6")
    for(t in ticks)L(276,Y(t),505,Y(t),if(t==0)ink else rule,if(t==0)1.06 else .67,if(t==0)"42"else 1)
    for(j in 1:2){
      x <- xx+c(-4.8,4.8)[j];co <- ss[j]
      d <- subset(z$spec,term==score[j])
      L(x,Y(d$lo),x,Y(d$hi),co,1.25)
      for(y in list(Y(d$lo),Y(d$hi)))L(x-2.34,y,x+2.34,y,co,1)
      pt(x,Y(d$beta),2.92,white)
      if(j==1)pt(x,Y(d$beta),2.33,co) else for(i in 1:7)dia(x[i],Y(d$beta[i]),2.73,co)
    }
    Tt(225,90,"Model",6.98,grey,TRUE)
    C(xx,90,c("Primary","\u226550","Refit","Single","No batch","Yield","PMI"),6.85,ink,TRUE)
    k <- as.matrix(z$des[,c("nuclei50","refit","single","batch","yield","logPMI")])
    labs <- c("\u226550 nuclei","Refit scale","Single batch","Batch terms","log\u2082 yield","log(1 + PMI)")
    L(224,96,506,96)
    ys <- 101.2+8.39*(0:5)
    for(j in 1:7){
      ix <- which(k[j,]>0)
      if(length(ix)>1)L(xx[j],min(ys[ix]),xx[j],max(ys[ix]),ink,1.0)
      pt(xx[j],ys,1.54,"#D7E3E8")
      if(length(ix))pt(xx[j],ys[ix],2.37,ink)
    }
    Tt(225,ys,labs,6.87,grey)
    Tt(225,154,"Donors",7.05,grey,TRUE);C(xx,154,z$des$n,7.09,ink,TRUE)
  }
  resampling <- function(){
    titlep(4,98,"c","Resampling donors",8.68)
    R(212,98,"5,000 draws",7.09,grey,TRUE)
    X <- function(a)tr(a,c(-.67,.47),c(29,139))
    for(i in 1:2){
      d <- z$boot[i,]; y <- c(113,130)[i];co <- ss[i]
      Tt(5,y,score[i],7.51,co,TRUE)
      lo <- X(d$boot_lo);hi <- X(d$boot_hi)
      L(lo,y,hi,y,tint(co,.3),7.4)
      L(c(lo,hi),y-3,c(lo,hi),y+3,co,.95)
      L(X(d$loo_min),y,X(d$loo_max),y,co,4.1)
      pt(X(d$boot_median),y,2.32,ink,white,.8)
      R(212,y,ci_txt(d$boot_lo,d$boot_hi),7.01,co,TRUE)
    }
    L(X(0),108,X(0),135,grey,.81,"22")
    C(X(c(-.6,-.3,0,.3)),140,dx(c(-.6,-.3,0,.3)),6.69,grey)
    L(5,153,17,153,tint(sea,.3),7);Tt(21,153,"Central 95%",6.91,grey)
    pt(71,153,2,ink);Tt(76,153,"Median",6.91,grey)
    L(112,153,123,153,teal,4);Tt(127,153,"Leave-one-out range",6.91,grey)
  }
  # One open-to-solid segment per donor in the D34 by D14 plane.
  # Points are never moved, and the order denotes regions, not time.
  regional <- function(j) {
    off <- (j-1)*254; dat <- subset(z$regional,series==study[j])
    titlep(off+4,174,c("d","e")[j],paste0(study[j],"   (",nrow(dat)," pairs)"),8.86)
    pt(off+148,174,2.15,white,ink,1.05);Tt(off+153,174,regs[[j]][1],7.17,ink,TRUE)
    dia(off+198,174,2.75,ink);Tt(off+203,174,regs[[j]][2],7.17,ink,TRUE)
    top <- 194; bot <- 284
    Y <- function(a)tr(a,c(-1.8,5),c(bot,top))
    xt <- -1:2; yt <- -1:4
    for(k in 1:2){
      g <- c("Control","AD")[k];co <- c(blue,rust)[k]
      d <- dat[dat$group==g,]
      x0 <- off+c(28,144)[k];x1 <- x0+104
      X <- function(a)tr(a,c(-1.38,2.77),c(x0,x1))
      C((x0+x1)/2,186.5,paste0(g,"   n = ",nrow(d)),7.32,co,TRUE)
      if(k==1){
        R(x0-3.8,Y(yt),dx(yt),6.98,grey)
        C(off+7.5,(top+bot)/2,"D14",7.34,ink,TRUE,rot=90)
      }
      for(q in xt)L(X(q),top,X(q),bot,if(q==0)grey else rule,.68,if(q==0)"32"else 1)
      for(q in yt)L(x0,Y(q),x1,Y(q),if(q==0)grey else rule,.68,if(q==0)"32"else 1)
      L(x0,bot,x1,bot,grey,.76);L(x0,top,x0,bot,grey,.76)
      C(X(xt),291.4,dx(xt),6.94,grey)
      x <- X(d$D34_A);y <- Y(d$D14_A)
      u <- X(d$D34_B);v <- Y(d$D14_B)
      for(i in 1:nrow(d)){
        L(x[i],y[i],u[i],v[i],white,2.72)
        L(x[i],y[i],u[i],v[i],co,1.26)
      }
      # Symbols are designed to distinguish the two regions in grayscale.
      pt(x,y,1.93,white,co,1.11)
      for(i in seq_along(v)){
        dia(u[i],v[i],2.86,white);dia(u[i],v[i],2.39,co)
      }
    }
    C(off+139,303,"D34",7.31,ink,TRUE)
  }
  # Raw ages on two horizontal axes with the range overlap in light teal.
  ageplot <- function(){
    titlep(4,324,"f","Age overlap",8.67)
    pt(8,337,2.22,blue);Tt(13,337,"Control",6.93,blue,TRUE)
    dia(54,337,2.62,rust);Tt(59,337,"AD",6.93,rust,TRUE)
    bar(84,334,7,6,tint(teal,.19));Tt(94,337,"Overlap",6.95,sea)
    X <- function(t)tr(t,c(59,92),c(8,133))
    for(j in 1:2){
      sy <- 352+54*(j-1)
      rng <- subset(z$rng,accession==study[j])
      a <- max(rng$age_min); b <- min(rng$age_max)
      Tt(5,sy,study[j],7.16,ink,TRUE)
      R(136,sy,if(a==b)paste0(a," yr")else paste0(a,"\u2013",b," yr"),7.12,sea,TRUE)
      bar(X(a-.5),sy+6,X(b+.5)-X(a-.5),39,tint(teal,.17))
      for(k in seq(60,90,10))L(X(k),sy+6,X(k),sy+45,rule,.53)
      for(k in 1:2){
        g <- c("Control","AD")[k];co <- c(blue,rust)[k]
        w <- subset(z$ages,series==study[j] & group==g)$age
        yy <- sy+c(15.9,34)[k]
        L(X(min(w)),yy,X(max(w)),yy,co,1.0)
        # Stack repeated integer ages, keeping age positions exact.
        y <- yy+ave(w,w,FUN=function(s)seq_along(s)-(length(s)+1)/2)*5.24
        if(k==1)pt(X(w),y,2.06,blue,white,.46) else for(i in seq_along(w)){
          dia(X(w[i]),y[i],2.61,rust)
        }
      }
    }
    C(X(seq(60,90,10)),459,seq(60,90,10),6.89,grey)
    C(71,472,"Age (years)",7.18,grey,TRUE)
  }
  # Primary and covariate-adjusted estimates are paired by the exact same
  # region and score. All 12 primary tests are retained in panel h.
  contrasts <- function(){
    titlep(146,324,"g","AD and control contrasts",8.66)
    pt(151,337,2.14,white,ink,1.02);Tt(156,337,"Unadjusted",7,grey)
    dia(211,337,2.56,ink);Tt(216,337,"Age and sex adjusted",7,grey)
    p <- z$primary;a <- z$adjusted
    yy <- c(365,381,397,417,433,449)
    Tt(146,351,"Region",7,grey,TRUE)
    regs1 <- sub("_minus_"," \u2212 ",p$comparison[seq(1,12,2)])
    Tt(146,yy,regs1,7.02,ink,TRUE)
    L(146,407,346,407,rule,.82)
    for(k in 1:2){
      xo <- c(225,307)[k];co <- ss[k]
      X <- function(a)xo+34*a
      C(xo,351,score[k],7.44,co,TRUE)
      for(q in -1:1)L(X(q),357,X(q),454,if(q==0)grey else rule,.75,if(q==0)"42"else 1)
      i <- which(p$term==score[k])
      x <- X(p$beta[i]);u <- X(a$beta[i])
      L(x,yy-2.15,u,yy+2.15,co,1.34)
      pt(x,yy-2.15,2.15,white,co,1.16)
      for(j in seq_along(x))dia(u[j],yy[j]+2.15,2.57,co)
      C(X(-1:1),460,dx(-1:1),6.98,grey)
    }
    C(265,472,"AD \u2212 control  (score units)",7.18,grey,TRUE)
  }
  ranksplot <- function(){
    titlep(357,324,"h","Multiple testing",8.66)
    d <- z$ranks
    Tt(359,337,"12 regional tests",7,grey);R(505,337,"P (log scale)",7.02,grey,TRUE)
    Y <- function(w)tr(log10(w),log10(c(.003,1.24)),c(431,347))
    X <- function(g)tr(g,c(.55,12.45),c(380,505))
    tk <- c(.005,.01,.05,.1,.5,1)
    R(377,Y(tk),c(".005",".01",".05",".1",".5","1"),6.86,grey)
    L(380,Y(tk),505,Y(tk),rule,.55)
    xx <- X(d$rank); y <- Y(d$p);v <- Y(d$BH_boundary)
    poly(c(xx,rev(xx)),c(v,rep(431,12)),tint(sea,.11))
    pl(xx,v,sea,1.24)
    L(xx,v,xx,y,"#93A9B7",.76,"32")
    pt(xx,y,2.3,ink,white,.56)
    pt(xx[1],y[1],2.71,rust,white,.64)
    L(xx[1]+1,y[1]-3,xx[1]+11,y[1]-12,rust,.87)
    bar(xx[1]+11,y[1]-24,58,16,white)
    Tt(xx[1]+12,y[1]-20,"D14   OTC \u2212 OC",6.96,ink,TRUE)
    Tt(xx[1]+12,y[1]-12,paste0("P = ",sprintf("%.3f",d$p[1])),6.95,rust,TRUE)
    L(380,431,505,431,grey,.81);L(380,347,380,431,grey,.81)
    C(X(c(1,3,6,9,12)),437.9,c(1,3,6,9,12),6.93,grey)
    C(441,449,"Rank by P value",7.05,grey,TRUE)
    L(361,460,373,460,sea,1.22);Tt(377,460,"BH threshold at 5% FDR",6.97,sea)
    Tt(360,472,paste0("Minimum q = ",sprintf("%.3f",min(d$q12))),7.16,ink,TRUE)
  }
  figS2 <- function(){
    score_diagram();resampling();L(218,5,218,158);specplot()
    L(4,163,506,163);regional(1);regional(2)
    L(255,169,255,307);L(4,313,506,313)
    ageplot();L(141,319,141,478);contrasts()
    L(352,319,352,478);ranksplot()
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
    # Display-only geometry. These two files link the ink to the counts.
    histdat <- do.call(rbind,lapply(prep,function(cc)do.call(rbind,lapply(genes,function(g){
      v <- z$five[z$five$cohort==cc,g]
      bin <- bins(v)
      data.frame(preparation=cc,gene=g,lo_asinh=bin$mid-.25,hi_asinh=bin$mid+.25,
                  donors=round(bin$freq*length(v)),n=length(v),share=bin$freq)
    }))))
    verify("Frequency bins contain every observed donor",all(tapply(histdat$donors,histdat$preparation,sum)[prep]==5*c(47,141)) &&
            all(histdat$share*170<40.2))
    write_table(histdat,"Plot_2a_bins")
    tiles <- with(z$freq,data.frame(preparation=cohort,rule=test,n=n,
          joint=joint,decrease_only=denovo_down-joint,NAMPT_only=salvage_up-joint,
          neither=n-denovo_down-salvage_up+joint,expected=expected))
    verify("Mosaic cell areas reproduce all margins",all(rowSums(tiles[,4:7])==tiles$n) &&
          all(tiles[,4:7]>=0) && all(tiles$joint+tiles$NAMPT_only==z$freq$salvage_up))
    write_table(tiles,"Plot_2d_mosaics")
    verify("BH rank boundary stored in original results",all(z$ranks$rank==1:12) &&
          close_to(z$ranks$BH_boundary,.05*(1:12)/12) && all(z$ranks$p>z$ranks$BH_boundary))
    verify("All coordinates shown in the two studies",all(abs(z$regional$D34_A-.695)<2.075 &
          abs(z$regional$D34_B-.695)<2.075 & abs(z$regional$D14_A-1.6)<3.4 &
          abs(z$regional$D14_B-1.6)<3.4))
    verify("Contributions lie inside both panels",max(abs(c(z$parts$S_log,z$parts$B)))<5.55)
    write_table(data.frame(object=names(z),filename=paste0(unname(data_key[names(z)]),".csv"),rows=vapply(z,nrow,integer(1))),"Panel_files")
    file.copy(file.path(inp,c("Panel_sources.csv","Freeze.txt")),audit)
    write_table(data.frame(figure=c("Figure2","FigureS2"),width_mm=180,height_mm=170,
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
      export_plate("Figure2",fig2,ext)
      export_plate("FigureS2",figS2,ext)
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
    pngs <- file.path(figs,c("Figure2_300dpi.png","FigureS2_300dpi.png"))
    verify("Word media",file.copy(pngs,file.path(md,c("image1.png","image2.png"))))
    fn <- file.path(word,"AD9_Stage6_2_v2_Result2.docx")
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


  index_hash <- "a73f6dac05f2c001235d98dbb211382c"
  run()
})
