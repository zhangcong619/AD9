# AD9  |  R source only  |  F1
# Local input directory: AD9_Stage6_1_v2/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage6_1_v2.zip
# Archive SHA-256: 79c23cc2a943e3153dab46180d5fe4f38a9e7e780747325013aa3169a3b21e55
# Original R SHA-256: cb6e50f986627313eff5aad4ea0116a971c6e009a9f8be5a013ed393325b8686
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9 Stage 6.1 v2   |   Frozen Result 1   |   Reproduction and art
# Place this file in E:/AD9/ and run
# source("E:/AD9/AD9_Stage6_1_v2.R", encoding="UTF-8")
#
# Base R only. No new fits, selection, clustering, bandwidths or resampling.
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
  project <- file.path(root,"AD9_Stage6_1_v2")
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
  load_data <- function(){
    readf <- function(s) read.csv(file.path(inp,paste0(s,".csv")),stringsAsFactors=FALSE,
                       check.names=FALSE,fileEncoding="UTF-8-BOM",na.strings=c("NA",""))
    z <- list()
    z$dens <- subset(readf("Figure3b_density"),gene %in% c("NAMPT","KYNU"))
    z$partition <- readf("Figure1f_disjoint_intersections")
    z$path <- readf("Figure1a_reaction_key")
    z$flow <- readf("Figure1f_donors")
    z$nf <- readf("Fig1A_flow")
    z$lib <- readf("Figure1g_libraries")
    z$gates <- readf("FigureS1e_original_panel")
    # Display-only cross-tabulation. Missing features are kept out of
    # the "measured but ineligible" category.
    g <- z$gates
    pass <- matrix(g$pass,ncol=3)
    keys <- ifelse(is.na(pass[,1]),"absent",apply(1*pass,1,paste0,collapse=""))
    names(keys) <- g$gene[1:50]
    z$sets <- data.frame(code=c("111","110","100","000","absent"))
    z$sets$n <- sapply(z$sets$code,function(k)sum(keys==k))
    z$sets$genes <- sapply(z$sets$code,function(k)paste(names(keys)[keys==k],collapse="|"))
    z$cmp <- readf("Table_S7_Primary_contrasts")
    z$ctrl <- readf("Figure2b_PFC")
    z$defs <- readf("Figure2a_eligible_counts")
    z$raw <- readf("Figure3a_source_long")
    z$libs <- readf("ROSMAP_NAMPT")
    z$matrix <- readf("Figure3a_heatmap")
    z$stats <- readf("Figure3a_all18")
    z$draws <- readf("Figure3d_draws")
    z$drawinfo <- readf("PFC_equal_yield")
    z$special <- c("NAMPT","KYNU")
    z$contours <- lapply(z$special,function(gn)readf(paste0("Figure3d_contours_",gn)))
    z$margins <- lapply(z$special,function(gn)readf(paste0("Figure3d_margins_",gn)))
    z$marks <- readf("Figure1c_archived_labels")
    z$clusters <- readf("FigureS1a_within_state_percent")
    z$st <- readf("FigureS1b_state_coverage")
    z$ari <- readf("FigureS1c_clustering")
    z$cross <- readf("State_by_cluster")
    z$cv <- readf("FigureS4b_pooled_performance")
    z$conf <- readf("Table_S49_Confusion")
    z$net <- readf("Figure1b_genes_clockwise")
    z$netcount <- readf("Figure1b_branch_counts")
    z$threshold <- readf("FigureS4c_thresholds")
    z$marker <- readf("FigureS4d_marker_scores")
    z$mkref <- readf("Table_S45_Heldout_module_summary")[1:2,]
    z$overlap <- readf("FigureS4e_regions")
    z$overref <- readf("Table_S54_Overlap")[1,]
    ex <- readf("10_Main_pair_coverage")
    z$external <- subset(ex,(scope=="SEA" & assay=="10Xv3.1" & region %in% c("MEC","DFC","MTG")) |
                         scope=="MSSM_clean")
    f <- gzfile(file.path(inp,"PanelB_rgba.gz"),"rb")
    on.exit(close(f))
    sz <- readBin(f,"integer",2L,size=4L,endian="little")
    verify("Original UMAP dimensions",identical(sz,c(2069L,1170L)))
    u <- readBin(f,"integer",prod(sz),size=4L,endian="little")
    verify("Original UMAP RGBA length",length(u)==prod(sz))
    dim(u) <- rev(sz)
    class(u) <- "nativeRaster"
    attr(u,"channels") <- 4L
    z$map <- u
    z
  }
  reconcile <- function(z){
    verify("Pathway genes",all(c("KMO","KYNU","HAAO","QPRT","NAMPT")%in%z$path$genes))
    verify("ROSMAP groups and donor counts",all(rowSums(z$flow[,2:4])==z$flow$total) &&
      all(z$flow$total==c(423,378,113,18)) && all(z$nf$nuclei[4:6]==c(66594,66102,12819)))
    v <- z$gates
    verify("Original panel",nrow(v)==150 && all(table(v$scope)==50) && sum(!v$feature_present)==3)
    verify("CPM gate counts",all(z$lib$n_CPM_pass<=z$lib$detected) &&
      all(z$lib$required_n==rep(c(47,16,16),each=5)) && all(z$lib$pass==(z$lib$n_CPM_pass>=z$lib$required_n & z$lib$total_count>=15)))
    l <- z$lib
    verify("QPRT was detected but did not qualify in paired states",
      all(l$detected[l$gene=="QPRT"]==c(352,98,94)) && all(l$n_CPM_pass[l$gene=="QPRT"]==c(95,0,0)))
    eligible <- intersect(subset(v,scope=="Paired_MG0" & pass)$gene,subset(v,scope=="Paired_MG2" & pass)$gene)
    verify("Two-state gene set",setequal(eligible,z$stats$gene) && length(eligible)==18)
    a <- subset(z$ctrl,term%in%c("D34","D14") & min_nuclei==20 & scale=="nonAD_SD" & group=="lateAD")
    b <- z$cmp
    verify("Four planned comparisons",nrow(a)==2 && all(b$term==c("D34","D14","I34","I14")) &&
       all(b$status[3:4]=="NOT_ESTIMABLE") && all(is.na(b$beta[3:4])) && all(a$q==1))
    for (k in c("beta","lo","hi","p","q")) verify(paste("ROSMAP results from two archives",k),
       close_to(a[[k]],b[[k]][1:2]))
    verify("Score definitions",all(z$defs$All==c(2,1,1)) && all(z$defs$Paired_MG0==c(1,0,1)) &&
      all(z$defs$Paired_MG2==c(1,0,1)))
    # Verify the archived order, TMM effective library sizes, paired logCPM
    # and the exact sign-test outputs. These are identity checks only.
    d <- z$raw
    e <- z$libs
    k <- match(d$id,e$id)
    verify("113 donor IDs",!anyNA(k) && nrow(e)==113 && all(e$n0>=20 & e$n2>=20) &&
      sum(e$n0+e$n2)==12819 && nrow(d)==2034 && all(table(d$gene,d$id)==1))
    eff <- c(e$lib0*e$nf0,e$lib2*e$nf2)
    lc <- function(x,s) {
      prior <- 2*s/mean(eff)
      log2((x+prior)*1e6/(s+2*prior))
    }
    verify("2034 paired log2 CPM differences using archived TMM factors",
      close_to(lc(d$MG0,eff[k]),d$log0) && close_to(lc(d$MG2,eff[k+113L]),d$log2) &&
      close_to(d$log2-d$log0,d$delta))
    m <- as.matrix(z$matrix[,-1])
    verify("Heatmap table order",all(d$id==colnames(m)[d$column]) &&
      all(d$gene==z$matrix$gene[d$row]) && close_to(m[cbind(d$row,d$column)],d$delta))
    verify("Diagnosis strip",all(subset(d,row==1)$group==rep(c("nonAD","earlyAD","lateAD"),c(56,39,18))) &&
      all(d$group==e$group[k]))
    s <- z$stats
    m <- m[match(s$gene,z$matrix$gene),]
    verify("Signs and tie",sum(s$ties)==1 && s$gene[s$ties==1]=="LAMP1" &&
      all(rowSums(m>0)==s$positive) && all(rowSums(m<0)==s$negative))
    verify("All 18 medians",close_to(apply(m,1,median),s$median))
    p0 <- mapply(function(n,nt)binom.test(n,nt,p=.5)$p.value,s$positive,s$untied)
    verify("18 exact P values",max(abs(p0/s$exact-1))<1e-8)
    for(n in c(18,50)){
      correct <- p.adjust(c(p0,rep(1,n-18)),"BH")[1:18]
      verify(paste("BH family",n),max(abs(correct/s[[paste0("BH",n)]]-1))<1e-8)
    }
    verify("Metabolic subset and significance",sum(s$metabolic)==8 && sum(s$BH18<.05)==8 &&
      sum(s$BH50<.05)==5 && identical(s$gene[s$metabolic & s$BH50<.05],"NAMPT"))
    verify("Original panel disjoint eligibility counts",all(z$sets$n==c(18,6,10,15,1)))
    verify("Donor intersections",all(z$partition$Both[1:3]==unlist(z$flow[3,2:4])) &&
      all(rowSums(z$partition[1:3,2:5])==unlist(z$flow[2,2:4])) &&
      all(colSums(z$partition[1:3,2:5])==unlist(z$partition[4,2:5])))
    for(geneName in z$special){
      a <- subset(z$dens,gene==geneName)
      b <- subset(z$raw,gene==geneName)$delta
      q <- subset(z$stats,gene==geneName)
      verify(paste("Archived density and quartiles",geneName),
        nrow(a)==300 && close_to(range(a$value),range(b)) &&
        all(a$density>=0) && close_to(a$height,a$density/max(a$density)) &&
        close_to(quantile(b,c(.25,.75)),c(q$Q1,q$Q3)))
    }
    verify("Direction intervals",all(s$lower<=s$fraction & s$fraction<=s$upper) &&
      all(sapply(1:18,function(i)close_to(binom.test(s$positive[i],s$untied[i])$conf.int,
                                        c(s$lower[i],s$upper[i])))))
    verify("Original resampling indices",all(table(z$draws$replicate,z$draws$gene)==1) &&
      nrow(z$draws)==2000 && all(with(z$draws, pos+neg+tie==113)))
    for(i in 1:2) {
      g <- z$special[i]
      a <- subset(z$draws,gene==g)
      b <- subset(z$drawinfo,gene==g)
      verify(paste("Archived draw summaries",g),nrow(a)==1000 &&
        close_to(quantile(a$median,c(.025,.5,.975)),c(b$pct025,b$median,b$pct975)) &&
        sum(a$median>0)==c(1000,57)[i])
      verify(paste("Marginals and contours",g),all(tapply(z$margins[[i]]$frequency,z$margins[[i]]$axis,sum)==1000) &&
        setequal(z$contours[[i]]$relative_peak,c(.25,.65)))
    }
    verify("Twelve reference states",setequal(z$marks$label,z$st$state) && sum(z$st$nuclei)==66594)
    verify("Clustering resolution",z$ari$communities[z$ari$primary]==13 &&
      round(z$ari$ARI_to_MG[z$ari$primary],3)==.289)
    cm <- xtabs(n~state+cluster,z$cross)
    cm <- cm[z$clusters$state,sprintf("C%02d",1:13)]
    verify("State by cluster proportions",sum(cm)==66594 && close_to(as.numeric(100*cm/rowSums(cm)),
      as.numeric(as.matrix(z$clusters[,2:14]))))
    cc <- as.matrix(z$conf[,-1])
    verify("Fivefold classification",sum(diag(cc))==47390 && sum(cc)==66594 &&
       all(z$cv$label==colnames(cc)) && close_to(diag(cc)/colSums(cc),z$cv$precision) &&
       close_to(diag(cc)/rowSums(cc),z$cv$recall))
    verify("Original gene order and totals",identical(v$gene,rep(v$gene[1:50],3)) &&
      all(tapply(v$pass,v$scope,sum,na.rm=TRUE)==c(34,24,18)) &&
      all(v$gene[!v$feature_present]=="CTSD"))
    verify("Block counts in extended network",all(z$netcount$n==as.vector(table(z$net$block))) &&
       all(sapply(3:6,function(i)all(tapply(z$net[[i]],z$net$block,sum)==z$netcount[[i]]))))
    verify("Separate extended network",nrow(z$net)==49 && sum(z$net$Common)==34 &&
       all((rowSums(z$net[,3:5])==3)==z$net$Common))
    verify("External coverage",nrow(z$external)==20 && all(z$external$both_above<=z$external$n) &&
      setequal(subset(z$external,gene=="KYNU")$both_above,c(36,34,30,103)))
    verify("DFC thresholds",nrow(z$threshold)==404 && subset(z$threshold,group=="All" & threshold==20)$eligible==34)
    verify("Held-out markers",nrow(z$marker)==34 && all(z$marker$held_MG0<0 & z$marker$held_MG2>0) &&
       close_to(c(mean(z$marker$held_MG0),mean(z$marker$held_MG2)),c(z$mkref$d0[1],z$mkref$d2[1])))
    verify("Shared regional donors",nrow(z$overlap)==21 && z$overref$nUnion==43 &&
      sum(z$overlap$DFC>0 & z$overlap$MTG>0)==17 && all(z$overlap$id%in%z$marker$id))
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
  arrow1 <- function(x,y,to,co=grey,dash=FALSE){
    L(x,y,to-2.6,y,co,.97,if(dash)"22" else 1)
    poly(c(to-3.1,to,to-3.1),c(y-1.65,y,y+1.65),co)
  }
  grade <- function(x,lim=c(-2,2)) {
    rgb1 <- colorRamp(c("#173F76","#487CB6","#AECBE0","#FCFBF6","#F4C0A6","#D46742","#98282D"))(
                     pmax(0,pmin(1,(x-lim[1])/diff(lim))))
    rgb(rgb1[,1],rgb1[,2],rgb1[,3],maxColorValue=255)
  }
  preview <- function(fun,name,dpi=195){
    png(file.path(root,name),width=180,height=170,units="mm",res=dpi,type="cairo",bg=white)
    on.exit(dev.off())
    grid.newpage()
    fun()
  }



  # 3. Main figure. Frozen embedding, biochemical context and participants.
  umap <- function(){
    titlep(4,8.2,"a","ROSMAP microglia")
    R(187,8.2,"Prefrontal cortex",7,grey)
    Tt(5,19.3,"66,594 nuclei from 423 donors",7.15,grey,TRUE)
    w <- 168
    h <- w*1170/2069
    x <- 9
    y <- 25
    # Original pixels. The anchors carry reference-state names, not predictions.
    grid.raster(z$map,ux(x+w/2),uy(y+h/2),width=ux(w),height=hh(h),interpolate=TRUE)
    v <- z$marks
    cx <- x+w*v$x_fraction
    cy <- y+h*v$y_fraction
    for(a in seq(0,2*pi,length.out=11)[-1])
      C(cx+.66*cos(a),cy+.66*sin(a),v$label,6.85,white,TRUE)
    C(cx,cy,v$label,6.85,ink,TRUE)
    L(13,88,34,88,grey,.9);L(13,88,13,71,grey,.9)
    C(24,94,"UMAP 1",6.55,grey)
    C(7,79,"UMAP 2",6.55,grey,rot=90)
    Tt(5,126,"MG0",7.2,blue,TRUE)
    Tt(23,126,"Homeostatic",6.85)
    R(88.5,126,"17,133",6.9,blue,TRUE)
    L(93,121,93,131)
    Tt(99,126,"MG2",7.2,rust,TRUE)
    Tt(117,126,"Inflammatory I",6.85)
    R(187,126,"9,744",6.9,rust,TRUE)
  }
  pathway <- function(){
    titlep(199,8.2,"b","Kynurenine metabolism and NAD\u207a salvage")
    R(505,8.2,"Flux unmeasured",6.9,grey)
    x <- c(209,252,302,350,400,451,493)
    C(x,33,c("Trp","NFK","Kyn","3-HK","3-HAA","QA","NaMN"),7.45,ink,TRUE)
    w <- c(8,10,9,11,14,8,13)
    for(i in 1:6) arrow1(x[i]+w[i],33,x[i+1]-w[i+1],teal,i==5)
    C(c(230,277,325,374,427,470),22,c("IDO1/2, TDO2","AFMID","KMO","KYNU","HAAO","QPRT"),
      c(6.5,7.35,7.35,7.35,7.35,7.35),sea,TRUE,TRUE)
    Tt(200,54,"Salvage",7.35,rust,TRUE)
    C(c(255,360,493),54,c("NAM","NMN","NAD\u207a"),7.95,ink,TRUE)
    arrow1(269,54,347,rust)
    arrow1(374,54,477,rust)
    C(308,45,"NAMPT",7.45,rust,TRUE,TRUE)
    C(425,45,"NMNAT1\u20133",7,grey,TRUE,TRUE)
    L(493,38,493,46.4,teal,1.15,"22")
    poly(c(491.3,493,494.7),c(46,49,46),teal)
  }
  # Every square is one donor at the labelled gate. Cells are packed
  # separately in each grid. Locations do not represent donor identities.
  selection <- function(){
    titlep(199,72,"c","Donor selection")
    R(505,72,"One square per donor",6.95,grey)
    f <- z$flow[1:3,]
    counts <- as.matrix(f[,2:4])
    for (i in 1:3){
      xx <- c(201,308,415)[i]
      Tt(xx,85,c("All donors","\u226520 nuclei","\u226520 per state")[i],7.1,grey,TRUE)
      R(xx+86.2,84.5,f$total[i],9.2,ink,TRUE)
      k <- 0:(f$total[i]-1)
      x <- rep(xx+k%%40*2.16,each=4)+c(0,1.81,1.81,0)
      y <- rep(92+(k%/%40)*2.16,each=4)+c(0,0,1.81,1.81)
      grid.polygon(ux(x),uy(y),id=rep(k+1,each=4),
                   gp=gpar(fill=rep(groupcol,counts[i,]),col=NA))
      if(i!=3)arrow1(xx+90,102,xx+102,grey)
    }
    Tt(200,126,"Paired donors",7,grey,TRUE)
    x <- c(271,348,434)
    bar(x,123.4,5,5,groupcol)
    Tt(x+8.6,126,paste0(names(f)[2:4],"   ",counts[3,]),7.25,groupcol,TRUE)
  }
  # Concentric angular segments are fractions of all libraries in one scope.
  arc <- function(x,y,ra,rb,u,v,col,n=64L){
    if(v<=u)return(invisible(NULL))
    a <- seq(u,v,length.out=n)*2*pi
    poly(x+c(ra*sin(a),rev(rb*sin(a))),y-c(ra*cos(a),rev(rb*cos(a))),col)
  }
  coverage <- function(){
    titlep(4,143,"d","Library coverage")
    R(247,143,"At CPM cutoff / nonzero",7,grey,TRUE)
    gn <- c("KMO","KYNU","HAAO","QPRT","NAMPT")
    ys <- 166+11.45*(0:4)
    Tt(5,ys,gn,7.38,c(ink,sea,ink,ink,rust),TRUE,it=TRUE)
    for(j in 1:3){
      v <- subset(z$lib,scope==c("All","Paired_MG0","Paired_MG2")[j])
      v <- v[match(gn,v$gene),]
      x <- c(54,126,198)[j]
      C(x+19,154.5,paste0(c("All","MG0","MG2")[j]," (",v$n[1],")"),7.15,grey,TRUE)
      for(i in 1:5){
        p <- v$n_CPM_pass[i]/v$n[i]
        q <- v$detected[i]/v$n[i]
        arc(x,ys[i],5.05,2.25,0,1,"#E9EFF2")
        arc(x,ys[i],5.05,2.25,p,q,"#A0B6C7")
        arc(x,ys[i],5.05,2.25,0,p,if(v$pass[i])teal else blue)
      }
      Tt(x+9,ys,paste0(v$n_CPM_pass," / ",v$detected),7.05,ifelse(v$pass,sea,ink),v$pass)
    }
    bar(c(5,62,143,208),219.7,5.3,5.3,c(teal,blue,"#A0B6C7","#E9EFF2"))
    Tt(c(13,70,151,216),222.2,c("Qualifying","Below minimum","Below CPM","Zero"),6.75,grey)
  }
  effects <- function(){
    titlep(259,143,"e","Adjusted lateAD \u2212 nonAD contrasts")
    R(505,143,"n = 378",7.25,grey,TRUE)
    Tt(260,155,"Score",6.9,grey,TRUE)
    C(338,155,"Difference",6.9,grey,TRUE)
    C(439,155,"Estimate [95% CI]",6.9,grey,TRUE)
    R(505,155,"q",7.05,grey,TRUE)
    a <- z$cmp[1:2,]
    y <- c(168,182)
    X <- function(xx)tr(xx,c(-.7,.5),c(288,385))
    L(X(0),161,X(0),189,grey,.9,"33")
    L(288,y,385,y,rule,.65)
    L(X(a$lo),y,X(a$hi),y,blue,1.7)
    for(h in list(a$lo,a$hi))L(X(h),y-2.6,X(h),y+2.6,blue,1.18)
    pt(X(a$beta),y,2.83,blue,white,.76)
    Tt(260,y,a$term,7.25,ink,TRUE)
    R(481,y,paste0(pm(a$beta)," [",pm(a$lo),", ",pm(a$hi),"]"),7,ink)
    R(505,y,sprintf("%.2f",a$q),7,grey)
    C(X(c(-.6,-.3,0,.3)),194,c("\u22120.6","\u22120.3","0","0.3"),6.6,grey)
    L(259,200,505,200)
    Tt(260,209,"MG2 \u2212 MG0",7.4,ink,TRUE)
    R(505,209,"I34 and I14 not estimable",7.3,ink,TRUE)
    Tt(260,221,"No paired library reached the",7.05,grey)
    Tt(357,221,"QPRT",7.05,ink,TRUE,it=TRUE)
    Tt(380.5,221,"cutoff.",7.05,grey)
  }


  # 18 genes by 113 donors, with a linked display of the direction
  # fraction and its archived exact interval. No cell is downsampled.
  matrix_plot <- function(){
    titlep(4,238,"f","Paired expression differences",8.55)
    Tt(154,238,"\u0394 = MG2 \u2212 MG0  (log\u2082 CPM)",7.05,grey,TRUE)
    bar(278+seq(0,54,length.out=100),235.3,1.02,5.4,grade(seq(-2,2,length.out=100)))
    R(275,238,"\u22122",6.85,grey);Tt(336,238,"+2",6.85,grey)
    pt(c(377,441),238,2.2,c(sea,white),sea,1.05)
    Tt(c(383,447),238,c("q < 0.05","q \u2265 0.05"),7.05,ink)
    m <- as.matrix(z$matrix[,-1])
    gn <- z$matrix$gene
    s <- z$stats[match(gn,z$stats$gene),]
    h <- 6.92
    y <- 258+h*(0:17)+ifelse(1:18>8,1.85,0)
    a <- 43
    b <- 310
    sizes <- as.numeric(z$flow[3,2:4])
    ticks <- tr(c(0,cumsum(sizes)),c(0,113),c(a,b))
    for(i in 1:3){
      C((ticks[i]+ticks[i+1])/2,249,paste0(c("nonAD","earlyAD","lateAD")[i]," (",sizes[i],")"),
        6.95,groupcol[i],TRUE)
      bar(ticks[i]+.2,253,diff(ticks)[i]-.4,1.6,groupcol[i])
    }
    Tt(5,249,"Gene",6.95,grey,TRUE)
    C(c(330,401,466,495),249,c("Median","MG2 higher (95% CI)","BH18","BH50"),6.9,grey,TRUE)
    for(i in c(1,2))bar(3,y[i]-h/2,504,h,tint(c(rust,teal)[i],.08))
    for(i in seq(3,17,2))bar(312,y[i]-h/2,194,h,light)
    w <- (b-a)/113
    bar(rep(a+w*(0:112),each=18),rep(y-h/2,113),w+.055,h+.045,grade(as.vector(m)))
    for(xx in ticks[2:3])L(xx,y[1]-h/2,xx,y[18]+h/2,white,1.65)
    L(4,(y[8]+y[9])/2,506,(y[8]+y[9])/2,rule,.8)
    gcol <- c(rust,sea,rep(ink,16))
    Tt(5,y,gn,6.67,gcol,s$BH18<.05,it=TRUE)
    R(344,y,pm(s$median),6.67,gcol,s$BH18<.05)
    X <- function(v)353+66*v
    L(X(c(0,.5,1)),254.6,X(c(0,.5,1)),381,c(rule,grey,rule),.68,c("solid","33","solid"))
    co <- ifelse(s$fraction>.5,teal,blue)
    L(X(s$lower),y,X(s$upper),y,co,1.45)
    pt(X(s$fraction),y,1.93,co,white,.55)
    R(448,y,sprintf("%.1f%%",s$fraction*100),6.65,gcol,s$BH18<.05)
    for(i in 1:2) {
      vals <- s[[c("BH18","BH50")[i]]]
      pt(c(466,495)[i],y,1.95,ifelse(vals<.05,sea,white),ifelse(vals<.05,sea,mute),.95)
    }
  }
  # The one-sided densities and IQRs come from the frozen archive.
  # A deterministic greedy packing only separates overlapping marks
  # vertically. All x-coordinates remain the original paired values.
  packed <- function(x,spacing=1.55) {
     ord <- order(x)
     rows <- numeric(length(x))
     last <- -Inf
     for(i in ord) {
       j <- which(x[i]-last>=spacing)[1L]
       if(is.na(j))j <- length(last)+1L
       last[j] <- x[i]
       rows[i] <- j-1L
     }
     rows
  }
  rain <- function(){
    titlep(4,392,"g","Individual donors",8.55)
    R(175,392,"n = 113",7,grey,TRUE)
    X <- function(v)tr(v,c(-2.32,3.52),c(8,174))
    L(X(-2:3),401,X(-2:3),452,rule,.53)
    for(i in 1:2){
      y <- c(414,441)[i]
      g <- z$special[i]
      co <- c(rust,teal)[i]
      den <- subset(z$dens,gene==g)
      v <- subset(z$stats,gene==g)
      d <- subset(z$raw,gene==g)
      height <- y-12*den$height
      xx <- X(den$value)
      poly(c(xx,rev(xx)),c(height,rep(y,length(xx))),tint(co,.24))
      pl(xx,height,co,1.1)
      L(8,y,174,y,mute,.72)
      tx <- X(d$delta)
      row <- packed(tx,1.32)
      sep <- min(1.48,9.7/max(row))
      pt(tx,y+1.6+sep*row,.625,shade(co,.84))
      L(X(v$Q1),y-1.2,X(v$Q3),y-1.2,co,2.35)
      dia(X(v$median),y-1.2,2.8,white)
      dia(X(v$median),y-1.2,2.15,co)
      if(i==1)Tt(8,405,g,7.2,co,TRUE,it=TRUE)
      if(i==2)R(174,432,g,7.2,co,TRUE,it=TRUE)
    }
    L(X(0),399,X(0),453,ink,.85,"33")
    C(X(-2:3),460,dx(-2:3),6.75,grey)
    C(91,472,"\u0394 per donor (log\u2082 CPM)",6.95,grey,TRUE)
  }
  equal_yield <- function(i){
    b <- 186+(i-1)*161
    g <- z$special[i]
    v <- subset(z$draws,gene==g)
    m <- subset(z$drawinfo,gene==g)
    co <- c(rust,teal)[i]
    xlim <- list(c(.37,.97),c(-.31,.12))[[i]]
    ylim <- list(c(73.5,98.5),c(28.5,64.5))[[i]]
    xt <- list(seq(.4,.9,.1),seq(-.3,.1,.1))[[i]]
    yt <- list(seq(75,95,5),seq(30,60,10))[[i]]
    x1 <- b+22;x2 <- b+139
    top <- 417;bot <- 453
    X <- function(x)tr(x,xlim,c(x1,x2))
    Y <- function(y)tr(y,ylim,c(bot,top))
    Tt(b+4,403,g,7.5,co,TRUE,it=TRUE)
    R(b+157,403,paste0(formatC(sum(v$median>0),big.mark=",",format="d")," positive medians"),6.85,co,TRUE)
    mg <- z$margins[[i]]
    hx <- subset(mg,axis=="draw_median")
    hy <- subset(mg,axis=="donors_positive")
    h <- 8*hx$frequency/max(hx$frequency)
    bar(X(hx$start)+.09,415.8-h,X(hx$end)-X(hx$start)-.18,h,tint(co,.72))
    bar(x2+1.1,Y(hy$end)+.05,14*hy$frequency/max(hy$frequency),
        Y(hy$start)-Y(hy$end)-.1,tint(co,.72))
    bar(X(m$pct025),top,X(m$pct975)-X(m$pct025),bot-top,tint(co,.078))
    L(X(xt),top,X(xt),bot,rule,.48)
    L(x1,Y(yt),x2,Y(yt),rule,.48)
    if(i==2)L(X(0),top-1,X(0),bot,ink,1.1)
    pt(X(v$median),Y(v$pos),.64,shade(co,.29))
    cs <- z$contours[[i]]
    for(k in unique(cs$path)){
      u <- cs[cs$path==k,]
      pl(X(u$x),Y(u$y),co,if(u$relative_peak[1]>.5)1.03 else .68)
    }
    L(X(m$median),top-2,X(m$median),bot,co,1.25,"23")
    L(x1,bot,x2,bot,grey,.83)
    R(x1-2.8,Y(yt),yt,6.35,grey)
    C(b+5,435,"n (\u0394 > 0)",6.45,grey,TRUE,rot=90)
    C(X(xt),460,dx(round(xt,2)),6.7,grey)
    C(b+84,472,paste0(pm(m$median),"   Central 95% [",pm(m$pct025),", ",pm(m$pct975),"]"),6.95,co,TRUE)
  }
  fig1 <- function(){
    umap()
    L(193,4,193,130)
    pathway()
    L(199,62,506,62)
    selection()
    L(4,134.5,506,134.5)
    coverage()
    effects()
    L(253,139,253,225)
    L(4,229.7,506,229.7)
    matrix_plot()
    L(4,384,506,384)
    rain()
    L(181,388,181,476)
    titlep(187,392,"h","Equal-yield sampling",8.55)
    R(505,392,"1,000 draws   \u00b7   20 nuclei per state   \u00b7   Median \u0394 (log\u2082 CPM)",6.9,grey,TRUE)
    equal_yield(1)
    equal_yield(2)
  }



  # 4. Figure S1. Original labels versus re-clustered nuclei.
  # Stratum gaps permit legible labels but all ribbons have a single
  # scale and preserve the exact marginal counts at both ends.
  fnum <- function(x) formatC(x,format="d",big.mark=",")
  alignment <- function(){
    titlep(4,8.2,"a","Reference states and Leiden clusters",8.55)
    R(270,8.2,"ARI = 0.289",7.25,grey,TRUE)
    Tt(5,21,"State",6.95,grey,TRUE)
    R(53,21,"Nuclei",6.95,grey,TRUE)
    C(137,21,"66,594 nuclei",7.15,grey,TRUE)
    Tt(219,21,"Cluster",6.95,grey,TRUE)
    R(270,21,"Nuclei",6.95,grey,TRUE)
    v <- z$clusters
    mat <- as.matrix(xtabs(n~state+cluster,z$cross)[v$state,sprintf("C%02d",1:13)])
    scale <- 85/sum(mat)
    dims <- function(n){
      h <- n*scale
      space <- pmax(h+1,8.3)
      mid <- 95.7-sum(space)/2+cumsum(space)-space/2
      list(mid=mid,start=mid-h/2,h=h)
    }
    a <- dims(rowSums(mat))
    b <- dims(colSums(mat))
    x1 <- 62;x2 <- 211
    la <- a$start+cbind(0,t(apply(mat,1,cumsum)))*scale
    lb <- sweep(rbind(0,apply(mat,2,cumsum))*scale,2,b$start,"+")
    u <- seq(0,1,length.out=66)
    x <- x1+(x2-x1)*u
    q <- u*u*(3-2*u)
    state_col <- ifelse(v$state=="MG0",blue,ifelse(v$state=="MG2",rust,"#8BAABD"))
    for(i in c(which(!v$state%in%c("MG2","MG0")),which(v$state%in%c("MG2","MG0")))){
      for(j in 1:13) {
        if(mat[i,j]==0)next
        y <- la[i,j]+(lb[i,j]-la[i,j])*q
        y2 <- y+mat[i,j]*scale
        accent <- v$state[i]%in%c("MG0","MG2")
        col <- shade(state_col[i],if(accent).68 else if(v$leading_cluster[i]==colnames(mat)[j]).49 else .22)
        poly(c(x,rev(x)),c(y,rev(y2)),col)
      }
    }
    bar(x1-4.3,a$start,4.3,a$h,state_col)
    bar(x2,b$start,4.3,b$h,"#547689")
    co <- ifelse(v$state%in%c("MG0","MG2"),state_col,ink)
    Tt(5,a$mid,v$state,6.94,co,TRUE)
    R(53,a$mid,fnum(rowSums(mat)),6.95,co)
    Tt(221,b$mid,colnames(mat),6.95,ink,TRUE)
    R(270,b$mid,fnum(colSums(mat)),6.95,ink)
  }
  performance <- function(){
    titlep(281,8.2,"b","State labels in held-out donors",8.55)
    R(505,8.2,"71.2% correct",7.1,sea,TRUE)
    cv <- z$cv[match(z$clusters$state,z$cv$label),]
    y <- 34+11.1*(0:11)
    X <- function(x)tr(x,c(.20,1),c(313,426))
    for(i in seq(1,12,2))bar(281,y[i]-5.55,225,11.1,light)
    mark <- cv$label%in%c("MG0","MG2")
    bar(281,y[mark]-5.55,225,11.1,c(tint(rust,.075),tint(blue,.075)))
    Tt(282,21,"State",6.85,grey,TRUE)
    C(X((1:5)/5),21,paste0(1:5*20,"%"),6.65,grey)
    pt(443,21,2.05,white,blue,1.2)
    Tt(447,21,"Prec.",6.85,blue,TRUE)
    dia(477,21,2.3,rust)
    Tt(481,21,"Recall",6.85,rust,TRUE)
    L(X((1:5)/5),28,X((1:5)/5),161,rule,.6)
    Tt(282,y,cv$label,7.03,ifelse(cv$label=="MG0",blue,ifelse(cv$label=="MG2",rust,ink)),TRUE)
    L(X(cv$precision),y,X(cv$recall),y,"#95ADBC",1.56)
    pt(X(cv$precision),y,2.22,white,blue,1.14)
    for(j in 1:12)dia(X(cv$recall[j]),y[j],2.55,rust)
    R(465,y,sprintf("%.1f",cv$precision*100),7.02,blue,mark)
    R(502,y,sprintf("%.1f",cv$recall*100),7.02,rust,mark)
  }
  upset <- function(){
    titlep(4,180,"c","ROSMAP panel",8.55)
    R(141,180,"50 genes",6.95,grey,TRUE)
    Tt(5,193,"Eligibility intersections",7.1,ink,TRUE)
    x <- 47+20.95*(0:4)
    v <- z$sets
    y <- c(256,269,282)
    cl <- c(teal,blue,blue,"#8099AB",white)
    Y <- function(x)244-2.02*x
    L(37,Y(c(0,10)),141,Y(c(0,10)),rule,.55)
    bar(x-5.65,Y(v$n),11.3,2.02*v$n,cl,c(rep(NA,4),grey),.91)
    C(x,Y(v$n)-5.5,v$n,7.65,c(sea,blue,blue,grey,grey),TRUE)
    Tt(5,y,c("All","MG0","MG2"),7.1,ink,TRUE)
    bar(37,263,104,12,light)
    for(i in 1:4){
      inc <- as.logical(as.numeric(strsplit(v$code[i],"")[[1]]))
      if(sum(inc)>1)L(x[i],min(y[inc]),x[i],max(y[inc]),cl[i],1.8)
      pt(x[i],y,2.63,ifelse(inc,cl[i],"#D3DFE5"))
    }
    L(x[5]-2.25,y-2.25,x[5]+2.25,y+2.25,grey,1.05)
    L(x[5]+2.25,y-2.25,x[5]-2.25,y+2.25,grey,1.05)
    Tt(5,297,"18 genes passed in both states",6.95,sea,TRUE)
    Tt(5,308,"\u00d7   CTSD absent from matrix",6.75,grey)
  }
  # Each radial column is a gene. The same ordered gene is shown at
  # three radii. Width and radius carry no continuous information.
  wheel <- function(){
    titlep(153,180,"d","Extended network",8.55)
    R(308,180,"49 genes",6.95,grey,TRUE)
    center <- c(230,241)
    a <- z$net
    block <- z$netcount
    cls <- c(blue,teal,violet)
    n <- nrow(a)
    gap <- .009
    w <- (1-7*gap)/n
    s <- 0
    for(j in 1:7){
      idx <- which(a$block==block$branch[j])
      lo <- s+gap/2
      for(k in idx){
        for(b in 1:3){
          outer <- 38.8-(b-1)*6.1
          arc(center[1],center[2],outer,outer-5.46,s+gap/2+.00095,
               s+gap/2+w-.00095,if(a[k,b+2])cls[b] else "#DFE8ED",9)
        }
        s <- s+w
      }
      hi <- s+gap/2
      arc(center[1],center[2],40.8,40,lo,hi,if(j%%2) grey else mute)
      theta <- (lo+hi)*pi
      px <- c(240,273,291,291,266,181,179)[j]
      py <- c(192.5,202.5,225,254,282,279.5,203)[j]
      branch <- c("Trp entry","KAT","Oxidative","Synthesis","Salvage","NAD\u207a use","Redox")[j]
      bx <- center[1]+42.3*sin(theta)
      by <- center[2]-42.3*cos(theta)
      if(j%in%c(2,3,4,5,6,7)){
        to <- c(0,264,273,274,253,196,192)[j]
        L(bx,by,to,py,mute,.72)
        C(px,py-3.7,branch,6.45,ink,TRUE)
        C(px,py+4.3,paste0(block$Common[j],"/",block$n[j]),6.65,grey)
      }else{
        C(px,py,paste0(branch,"  ",block$Common[j],"/",block$n[j]),6.55,ink,TRUE)
      }
      s <- s+gap
    }
    C(center[1],237,"34 / 49",9.9,ink,TRUE)
    C(center[1],248,"shared",7.15,grey,TRUE)
    for(j in 1:3){
      x <- c(151,208,265)[j]
      bar(x,296,4.9,4.9,cls[j])
      Tt(x+6.9,298.5,names(a)[j+2],6.6,cls[j],TRUE)
      C(x+23,308.5,paste0(sum(a[,j+2])," genes"),6.5,grey)
    }
  }

  thresholds <- function(){
    titlep(320,180,"e","SEA-AD donor retention")
    R(505,179,"DFC",7.3,grey,TRUE)
    v <- z$threshold
    X <- function(x)tr(x,c(0,100),c(342,501))
    Y <- function(y)tr(y,c(0,100),c(269,202))
    L(342,Y(seq(0,100,25)),501,Y(seq(0,100,25)),rule,.58)
    L(X(seq(0,100,20)),269,X(seq(0,100,20)),202,rule,.58)
    L(X(20),199,X(20),269,ink,.94,"23")
    C(X(20),192,"20 nuclei",6.8,ink,TRUE)
    R(504,192,"34/80 donors (42.5%)",7.1,ink,TRUE)
    R(339,Y(seq(0,100,25)),seq(0,100,25),6.75,grey)
    C(X(seq(0,100,20)),276,seq(0,100,20),6.7,grey)
    C(319.8,235,"Eligible donors (%)",6.7,grey,TRUE,rot=90)
    C(423,287,"Minimum nuclei per mapped state",7,grey,TRUE)
    cols <- c(blue,violet,teal,ink)
    groups <- c("Lower","Intermediate","High","All")
    for(i in 1:4) {
      a <- v[v$group==groups[i],]
      n <- nrow(a)
      pl(X(rep(a$threshold,each=2)[-1]),Y(rep(a$percent,each=2)[-2*n]),cols[i],
         if(i==4)1.6 else 1.08,if(i==4)"52" else 1)
      pt(X(20),Y(a$percent[a$threshold==20]),1.85,cols[i],white,.55)
      x <- c(321,401,321,401)[i]
      y <- c(298,298,308,308)[i]
      L(x,y,x+11,y,cols[i],1.6,if(i==4)"52" else 1)
      Tt(x+14,y,paste0(groups[i],"   ",a$eligible[a$threshold==20],"/",a$total[1]),6.85,cols[i],TRUE)
    }
  }
  external <- function(){
    titlep(4,326,"f","Paired gene coverage",8.55)
    Tt(5,339,"Donors meeting both CPM cutoffs",7.1,grey)
    xx <- c(55,89,123,157)
    C(xx,357,c("MEC","DFC","MTG","MSSM"),7.05,ink,TRUE)
    C(xx,366,paste0("n = ",c(36,34,30,104)),6.55,grey)
    C(89,348,"SEA-AD",6.45,sea,TRUE)
    C(157,348,"PsychAD",6.45,blue,TRUE)
    L(41,348,69,348,teal,1.25);L(109,348,137,348,teal,1.25)

    gn <- c("KYNU","HAAO","KMO","AFMID","QPRT")
    y <- 378+15.7*(0:4)
    Tt(5,y,gn,7.1,ink,TRUE,it=TRUE)
    pal <- colorRampPalette(c("#F0F5F6","#9DCFC4","#288F81","#006057"))(101)
    for(j in 1:4){
      v <- z$external[z$external$region==c("MEC","DFC","MTG","DLPFC")[j],]
      v <- v[match(gn,v$gene),]
      q <- v$both_above/v$n
      bar(xx[j]-16.3,y-7.2,32.6,14.4,pal[round(q*100)+1])
      C(xx[j],y,v$both_above,7.9,ifelse(q>.60,white,ink),TRUE)
    }
    bar(41+seq(0,129,length.out=101),455,1.92,5.4,pal)
    C(c(43,106,164),467,c("0","50","100%"),6.7,grey)
    Tt(5,457.5,"Share",6.6,grey,TRUE)
  }
  markers <- function(){
    titlep(182,326,"g","Held-out markers",8.55)
    Tt(183,339,"SEA-AD DFC, 34 donors",7.0,grey)
    v <- z$marker
    a <- 221
    b <- 307
    yy <- function(x)tr(x,c(-.8,.8),c(445,354))
    tks <- seq(-.8,.8,.4)
    R(209,yy(tks),dx(round(tks,1)),6.7,grey)
    C(187,399,"MG2-like − MG0-like",6.8,grey,TRUE,rot=90)
    L(212,yy(tks),318,yy(tks),rule,.6)
    L(212,yy(0),318,yy(0),ink,.9,"32")
    la <- a+2.45*packed(yy(v$held_MG0),2.4)
    lb <- b-2.45*packed(yy(v$held_MG2),2.4)
    L(la,yy(v$held_MG0),lb,yy(v$held_MG2),shade("#6E8FA3",.46),.7)
    pt(la,yy(v$held_MG0),1.26,shade(blue,.78))
    pt(lb,yy(v$held_MG2),1.26,shade(rust,.78))
    for(i in 1:2) {
      val <- c(z$mkref$d0[1],z$mkref$d2[1])[i]
      x <- c(a,b)[i]
      co <- c(blue,rust)[i]
      dia(x,yy(val),3.9,white)
      dia(x,yy(val),3.1,co)
    }
    C(c(a,b),455,c("MG0","MG2"),7.1,c(blue,rust),TRUE)
    C(c(a,b),466,c("18 genes","36 genes"),6.9,grey)
  }

  regions <- function(){
    Tt(331,325.4,"h",11.7,sea,TRUE)
    Tt(342,326,"NAMPT",8.5,ink,TRUE,it=TRUE)
    Tt(375,326,"across regions",8.5,ink,TRUE)
    R(505,326,"21 donors",7.05,grey,TRUE)
    Tt(332,339,"17 positive in both regions",7.1,sea,TRUE)
    v <- z$overlap
    X <- function(x) tr(x,c(-.5,2.35),c(356,497))
    Y <- function(y) tr(y,c(-1.25,4.7),c(446,352))
    axis <- seq(-.5,2,.5)
    bar(X(0),352,497-X(0),Y(0)-352,tint(teal,.065))
    L(X(axis),352,X(axis),446,rule,.56)
    L(356,Y(-1:4),497,Y(-1:4),rule,.56)
    L(356,Y(0),497,Y(0),grey,.86,"32")
    L(X(0),352,X(0),446,grey,.86,"32")
    L(356,446,497,446,grey,.78);L(356,352,356,446,grey,.78)
    R(352,Y(-1:4),dx(-1:4),6.8,grey)
    C(X(axis),454,dx(axis),6.75,grey)
    C(426,466,"DFC \u0394 (log\u2082 CPM)",6.88,grey,TRUE)
    C(337,399,"MTG \u0394 (log\u2082 CPM)",6.88,grey,TRUE,rot=90)
    flag <- v$DFC*v$MTG>0
    cc <- ifelse(flag,teal,rust)
    L(X(v$DFC),347.5,X(v$DFC),351,shade(blue,.75),.83)
    L(498,Y(v$MTG),502,Y(v$MTG),shade(violet,.78),.87)
    pt(X(v$DFC[flag]),Y(v$MTG[flag]),2.45,shade(teal,.83),white,.65)
    for(i in which(!flag))dia(X(v$DFC[i]),Y(v$MTG[i]),2.7,rust)
    dia(448,339,2.45,rust)
    Tt(453,339,"Opposite signs",6.95,rust,TRUE)
  }
  figS1 <- function(){
    alignment()
    L(275.5,4,275.5,162)
    performance()
    L(4,170,506,170)
    upset()
    L(147,176,147,311)
    wheel()
    L(313,176,313,311)
    thresholds()
    L(4,316,506,316)
    external()
    L(177,323,177,473)
    markers()
    L(325,323,325,473)
    regions()
  }



  # 5. Files for each figure and independent machine-readable extracts.
  write_table <- function(x,name,directory=audit){
    write.csv(x,file.path(directory,paste0(name,".csv")),row.names=FALSE,
              fileEncoding="UTF-8",na="NA")
  }
  publish_data <- function(){
    dat <- path_new(file.path(out,"SourceData"))
    save_panel <- function(df,tag) write_table(df,tag,dat)
    save_panel(subset(z$path,id%in%c("R01","R02","R05","R07","R08","R09","R12","R14","R15","R16","R19")),"1b_reactions")
    save_panel(z$partition,"1c_disjoint_donor_sets")
    save_panel(z$dens,"1g_archived_density")
    save_panel(subset(z$raw,gene%in%z$special),"1g_individual_values")
    save_panel(z$sets,"S1c_intersections")
    save_panel(z$flow,"1c_donor_counts")
    save_panel(z$nf,"1c_nuclei")
    save_panel(z$lib,"1d_coverage")
    save_panel(z$cmp,"1e_planned_comparisons")
    save_panel(z$defs,"1e_score_eligibility")
    save_panel(z$raw,"1f_donor_differences")
    save_panel(z$matrix,"1f_matrix")
    save_panel(z$stats[match(z$matrix$gene,z$stats$gene),],"1f_gene_summary")
    save_panel(z$draws,"1h_draws")
    save_panel(z$drawinfo,"1h_summary")
    for(i in 1:2) {
      save_panel(z$contours[[i]],paste0("1h_contours_",z$special[i]))
      save_panel(z$margins[[i]],paste0("1h_margins_",z$special[i]))
    }
    save_panel(z$marks,"1a_label_anchors")
    save_panel(z$st,"1a_reference_states")
    save_panel(z$clusters,"S1a_within_state_percent")
    save_panel(z$cross,"S1a_state_cluster_counts")
    save_panel(z$ari,"S1a_resolution")
    save_panel(z$cv,"S1b_pooled_performance")
    save_panel(z$conf,"S1b_confusion")
    save_panel(z$gates,"S1c_original_panel")
    save_panel(z$net,"S1d_extended_network")
    save_panel(transform(z$netcount,display_name=c("Trp entry","KAT","Oxidative","Synthesis","Salvage","NAD+ use","Redox")),"S1d_branch_counts")
    save_panel(z$threshold,"S1e_thresholds")
    save_panel(z$external,"S1f_paired_coverage")
    save_panel(z$marker,"S1g_heldout_markers")
    save_panel(z$mkref,"S1g_marker_means")
    save_panel(z$overlap,"S1h_regional_differences")
    save_panel(z$overref,"S1h_overlap")
    file.copy(file.path(inp,c("Panel_sources.csv","Freeze.txt")),audit)
    write_table(data.frame(figure=c("Figure1","FigureS1"),width_mm=180,height_mm=170,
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
      export_plate("Figure1",fig1,ext)
      export_plate("FigureS1",figS1,ext)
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
    pngs <- file.path(figs,c("Figure1_300dpi.png","FigureS1_300dpi.png"))
    verify("Word media",file.copy(pngs,file.path(md,c("image1.png","image2.png"))))
    fn <- file.path(word,"AD9_Stage6_1_v2_Result1.docx")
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


  index_hash <- "6c0cb9e893689b6ed33c41c85a7c3765"
  run()
})
