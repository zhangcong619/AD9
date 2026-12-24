# AD9  |  R source only  |  F5
# Local input directory: AD9_Stage6_5_v3/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage6_5_v3.zip
# Archive SHA-256: d9cbd0ab7efc749a05c92b6f78a377d2957c46475cc2aa1dc63f821c9021589b
# Original R SHA-256: e98300288fcc263f3ae4b1506638044c5c718f0b5db9af099516c026d5995fc1
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9 Stage 6.5 v3   |   Frozen Result 5   |   Reproduction and art
# Place this file in E:/AD9/ and run
# source("E:/AD9/AD9_Stage6_5_v3.R", encoding="UTF-8")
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
  project <- file.path(root,"AD9_Stage6_5_v3")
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

  cc <- c("Fresh","Frozen")
  prepLabel <- c("FreshMG","PsychAD")
  metric <- c("Recognition","Proteases","Acidification","Gap")
  studies <- c("GSE205803","GSE165306","GSE229418")
  get1 <- function(d,...) {
    s <- list(...)
    for(nm in names(s)) d <- d[!is.na(d[[nm]]) & d[[nm]]==s[[nm]],,drop=FALSE]
    stopifnot(nrow(d)==1L)
    d
  }
  mix <- function(z) {
    a <- subset(z$mixture,model=="main"&omitted=="none"&zone=="P"&gene=="KYNU")
    a[order(as.numeric(sub("AD","",a$donor))),]
  }
  line_results <- function(z){
    key <- c("B","HAAO","QPRT","logS","Beq")
    do.call(rbind,lapply(key,function(s){
      a <- switch(s,B=z$primary,Beq=z$alternate,z$separate)
      m <- get1(a,model="main",phenotype="Phag",predictor=s)
      e <- get1(z$technical,model="technical",phenotype="Phag",predictor=s)
      data.frame(term=s,main=m$beta,lo=m$lo,hi=m$hi,
        adj_type=if(s=="B")"Holm P" else "BH q",
        adj=if(s=="B") m$Holm else m$q,extended=e$beta,lower=e$lo,upper=e$hi,q=e$q)
    }))
  }

  # Visual coordinates are never used to estimate effects.
  # Draw every complete AD donor. The four axes link measurements on
  # one donor and do not encode time, lineage or rank.
  profiles <- function(z){
    a <- z$donors[,c("cohort","id",metric)]
    a$order_in_group <- ave(seq_len(nrow(a)),a$cohort,FUN=seq_along)
    a
  }
  corr_xy <- function(z){
    a <- z$partial
    b <- function(co){
      r <- a[a$cohort==co,]
      r[match(metric,r$outcome),]
    }
    d <- b("Fresh"); e <- b("Frozen")
    data.frame(program=metric,r_cells=d$beta,r_nuclei=e$beta,
      q_cells=d$q,q_nuclei=e$q,lo_cells=d$lo,hi_cells=d$hi,
      lo_nuclei=e$lo,hi_nuclei=e$hi)
  }
  # Each positive event in its own coordinate window at the same scale.
  # Event IDs use array, y, then x. Do not join or pool the two arrays.
  sc <- .00556
  hitsHD <- function(z){
    a <- z$map[z$map$KYNU>0,]
    a <- a[order(a$fov,a$y,a$x),]
    a$event <- seq_len(nrow(a))
    a
  }
  windowHD <- function(z){
    hits <- hitsHD(z)
    do.call(rbind,lapply(seq_len(nrow(hits)),function(i){
      a <- z$map
      f <- hits[i,]
      a$dx <- a$x-f$x; a$dy <- a$y-f$y
      a <- a[a$fov==f$fov & abs(a$dx)<=500 & abs(a$dy)<=500,]
      a$event <- i
      a
    }))
  }
  # An exact point for every library. Displacement along the horizontal
  # categorical axis alone resolves overlaps. No libraries are paired.
  mouseLim <- list(c(7,8.3),c(11,12.3),c(7.5,9.7))
  scoreY <- function(x,i) tr(x,mouseLim[[i]],c(411,361))
  scorePos <- function(z){
    out <- list()
    for(i in 1:3) for(j in 1:2){
      a <- subset(z$mouse,study==studies[i] & group==c("negative","positive")[j])
      a <- a[order(a$Proteases),]
      a$y_pt <- scoreY(a$Proteases,i)
      a$x0 <- c(39,65)[j]+82*(i-1)
      a$x_pt <- NA_real_
      for(h in seq_len(nrow(a))){
        before <- seq_len(h-1L)
        for(v in c(0,-1,1,-2,2,-3,3,-4,4)*2.97){
          xx <- a$x0[h]+v
          if(all((a$y_pt[h]-a$y_pt[before])^2+(xx-a$x_pt[before])^2>=2.95^2)){
            a$x_pt[h] <- xx;break
          }
        }
      }
      out[[length(out)+1]] <- a[c("study","sample","group","Proteases","x0","x_pt","y_pt")]
    }
    do.call(rbind,out)
  }
  # Same donors, two classifications. The first is by CPM, the second
  # is by total counts. No transition is inferred.
  linksSEA <- function(z){
    do.call(rbind,lapply(c("SEA_MTG","SEA_DLPFC"),function(k){
      a <- z$seaCounts[z$seaCounts$key==k,]
      f <- factor(ifelse(a$P>a$M,"P","M"),levels=c("P","M"))
      g <- factor(ifelse(a$pumi>a$mumi,"P","M"),levels=c("P","M"))
      d <- as.data.frame(table(higher_CPM=f,higher_total=g),responseName="donors")
      data.frame(region=k,d)
    }))
  }

  # Printed hexagonal lattice. Counts are unweighted line-pool records.
  hx <- function(a) tr(a,c(-1.15,1.2),c(289,393))
  hy <- function(a) tr(a,c(-2.6,4.35),c(402,333))
  hexr <- 2.83

  hexbins <- function(z){
    h <- z$resid
    X <- hx(h$x); Y <- hy(h$y)
    g <- expand.grid(i=-15:15,j=-12:12)
    g$x <- hx(0)+sqrt(3)*hexr*(g$i+(g$j%%2)/2)
    g$y <- hy(0)+1.5*hexr*g$j
    ii <- vapply(seq_len(nrow(h)),function(k)which.min((X[k]-g$x)^2+(Y[k]-g$y)^2),1L)
    g$records <- tabulate(ii,nrow(g))
    subset(g,records>0)
  }
  reconcile <- function(z){
    verify("Archived result extracts",length(z)==44)
    d <- z$donors
    verify("Human AD pairs",nrow(d)==188 && !anyDuplicated(d$id) &&
          all(d$T_n>=20 & d$H_n>=20) && all(d$diagnosis=="Alzheimer disease"))
    for(p in c("T_","H_")){
      g <- function(k)d[[paste0(p,k)]]
      verify(paste(p,"index"),close_to(g("D"),(g("HAAO")+g("QPRT"))/2) &&
              close_to(g("B"),log2((g("NAMPT")+1)/(g("D")+1))))
      for(m in metric[1:3]){
        genes <- z$modules$gene[z$modules$program==m]
        verify(paste(p,m,"program"),close_to(g(m),rowMeans(log2(1+d[paste0(p,genes)]))))
      }
      verify(paste(p,"gap"),close_to(g("Gap"),g("Recognition")-(g("Proteases")+g("Acidification"))/2))
    }
    for(m in c(metric,"B")) for(i in 1:2){
      a <- d[d$cohort==cc[i],]
      u <- get1(z$state,cohort=cc[i],metric=m)
      v <- a[[m]]
      verify(paste(cc[i],m,"paired contrasts"),nrow(a)==c(47,141)[i] &&
          close_to(v,a[[paste0("T_",m)]]-a[[paste0("H_",m)]]) &&
          close_to(mean(v),u$avg) && sum(v>1e-9)==u$up)
      if(m!="B")verify(paste(cc[i],m,"association"),get1(z$partial,cohort=cc[i],outcome=m)$n==nrow(a))
    }
    # Check only the archived P-value families. Plots use original numbers.
    for(k in c("state","partial","sea","cargo","separate","alternate","technical","spatial","single")){
      a <- z[[k]]
      verify(paste(k,"BH"),close_to(p.adjust(a$p,"BH"),a$q))
    }
    verify("Holm families",close_to(p.adjust(z$ratios$p,"holm"),z$ratios$holm) &&
            close_to(p.adjust(z$primary$p,"holm"),z$primary$Holm))
    verify("Denominators",nrow(z$state)==18 && nrow(z$partial)==8 && nrow(z$cargo)==39 &&
            nrow(z$technical)==48 && nrow(z$alternate)==16 && nrow(z$separate)==18)
    verify("Direction and minimum q",identical(as.integer(subset(z$state,metric=="Proteases")$up),c(47L,108L))&&
           round(min(z$partial$q),3)==.564 && round(min(z$sea$q),3)==.894 && round(min(z$single$q),3)==.358)
    for(k in studies){
      a <- z$mouse[z$mouse$study==k,]; b <- get1(z$ratios,study=k)
      verify(paste(k,"libraries"),sum(a$group=="positive")==b$n1&&sum(a$group=="negative")==b$n0)
      verify(paste(k,"proteases"),close_to(a$Proteases,rowMeans(log2(1+a[c("CTSA","CTSB","CTSL","CTSS","LGMN")]))))
      verify(paste(k,"ratio"),close_to(a$B,log2((a$NAMPT+1)/(a$D+1))))
    }
    a <- get1(z$phagN,step="eligible",phenotype="Phag")
    verify("Phenotype hierarchy",a$wells==470&&a$records==219&&a$lines==169&&a$pools==14&&a$donors==165)
    verify("Record residuals and donor weights",nrow(z$resid)==a$records&&close_to(sum(z$resid$weight),165))
    verify("Cell models",close_to(round(line_results(z)$main,3),c(.409,-.368,.423,.760,.909)) &&
           close_to(round(line_results(z)$extended,3),c(.025,-.143,.221,.269,.254)))
    a <- profiles(z)
    verify("Profile identity",nrow(a)==188 && identical(a$id,z$donors$id) &&
           all(is.finite(as.matrix(a[,metric]))) && all(as.matrix(a[,metric])>=-2 & as.matrix(a[,metric])<=1.5))
    b <- corr_xy(z)
    verify("Rank plane limits and input coordinates",nrow(b)==4 && all(abs(b$r_cells)<=.35) &&
          all(abs(b$r_nuclei)<.18) && all(c(b$q_cells,b$q_nuclei)>.56))
    verify("Mouse point placement",all(abs(scorePos(z)$x_pt-scorePos(z)$x0)<12))
    verify("Library values",all(vapply(1:3,function(i){
       v <- scorePos(z); v <- v[v$study==studies[i],]
       close_to(v$Proteases,tr(v$y_pt,c(411,361),mouseLim[[i]]))
    },logical(1))))
    verify("Display totals",sum(hexbins(z)$records)==219 && nrow(scorePos(z))==51)
    verify("Hexagon scale",max(hexbins(z)$records)==9)
    for(k in c("GeoMx","LCM")){
      x <- z$haao[z$haao$study==k,]
      a <- get1(z$spatial,study=k,contrast="P_A")
      verify(paste(k,"HAAO paired"),nrow(x)==a$n && close_to(x$P-x$A,x$P_A) &&
              close_to(mean(x$P_A),a$mean) && sum(x$P_A>0)==a$plus)
    }
    a <- mix(z); b <- get1(z$kyn,study="LCM",contrast="P_A",term="KYNU")
    e <- get1(z$composition,model="main",omitted="none",zone="P",gene="KYNU")
    verify("One ten-donor STG sample",nrow(a)==10&&!anyDuplicated(a$donor)&&
            sum(a$observed>0)==9&&close_to(mean(a$observed),b$mean,1e-6))
    verify("Mixture components",close_to(a$observed-a$composition,a$residual)&&
           close_to(mean(a$residual),e$mean)&&close_to(mean(a$composition),e$composition))
    u <- get1(z$families,term="KYNU",study="LCM",contrast="P_A")
    verify("Same raw P, separate families",close_to(u$p,b$p)&&round(b$q,3)==.043&&round(u$q_all72,3)==.141)
    verify("Additional comparison families",
      round(get1(z$family21,contrast="P_A",gene="KYNU",component="observed")$q_three_contrasts,3)==.041 &&
      round(get1(z$family7,gene="KYNU")$q,4)==.0137)
    m <- get1(z$yield,bank="M",gene="KYNU")
    verify("MSSM RNA shares",m$n==166&&round(m$mean,1)==71.4&&round(m$equalRNA,1)==44.5&&m$P_rate_higher==134)
    for(i in 1:2){
      a <- get1(z$identity,key=c("SEA_MTG","SEA_DLPFC")[i],scheme="main",cut=5)
      h <- z$seaCounts[z$seaCounts$key==a$key,]
      verify(paste(a$key,"contingency counts"),nrow(h)==a$n && !any(h$P==h$M|h$mumi==h$pumi) &&
              sum(h$P>h$M)==a$plus && sum(h$mumi>h$pumi)==a$Mmajor &&
              sum(h$P>h$M & h$mumi>h$pumi)==a$higherP_and_Mmajor)
      verify(paste(a$key,"joint direction"),a$n==c(77,59)[i]&&a$higherP_and_Mmajor==c(64,48)[i])
    }
    for(bankCode in c("M","R","VA","RS")){
      r <- z$donorShare[z$donorShare$bank==bankCode,]
      m <- get1(z$yield,bank=bankCode,gene="KYNU")
      verify(paste(bankCode,"paired RNA denominators"),nrow(r)==m$n && all(r$nm>=20 & r$np>=20) &&
            close_to(r$Mic_RNA,100*r$lm/(r$lm+r$lp)) && close_to(r$Mic_UMI,100*r$M/(r$M+r$P)))
      verify(paste(bankCode,"source shares"),close_to(mean(r$Mic_UMI),m$mean) &&
             close_to(mean(r$Mic_equalRNA),m$equalRNA) && sum(r$pCPM>r$mCPM)==m$P_rate_higher &&
             sum(r$pCPM>r$mCPM & r$M>r$P)==m$both)
    }
    x <- z$map; u <- get1(z$blocks,dx="AD")
    verify("Map fields",length(unique(x$fov))==2 && all(x$fov%in%c("TMA_1","TMA_2")) &&
           max(x$x)<20000 && max(x$y)<19000 && min(x$x)>0 && min(x$y)>0)
    verify("HD centroids",nrow(x)==29645 && u$n==nrow(x)&&all(is.finite(x$x+x$y))&&all(x$KYNU%in%0:1))
    verify("Array-specific cell totals",identical(as.integer(table(x$fov)),c(12656L,16989L)))
    verify("HD detections",sum(x$KYNU)==8 && sum(x$type=="Microglia")==713 &&
      sum(x$KYNU[x$type=="Microglia"])==1 && sum(z$detection$positive)==sum(x$KYNU))
    w <- windowHD(z)
    verify("Event-centred fields",all(table(w$event[w$KYNU>0])==1) &&
           sum(w$KYNU)==8 && all(w$dx[w$KYNU>0]==0 & w$dy[w$KYNU>0]==0))
    verify("Centroid conservation",all(abs(w$dx)<=500 & abs(w$dy)<=500) &&
          !anyDuplicated(w[c("fov","x","y")]) &&
          all(hitsHD(z)$type==w$type[w$KYNU==1]) &&
          all(w$fov==hitsHD(z)$fov[w$event]))
    y <- linksSEA(z)
    verify("Paired donor categories",all(y$donors==c(1,0,64,12,0,0,48,11)))
    verify("Plaque zones",close_to(z$haao$PP-z$haao$A,z$haao$PP_A))
    verify("All eight event labels",all(vapply(seq_len(nrow(z$detection)),function(j){
      a <- z$detection[j,]; b <- x[x$type==a$type,]; nrow(b)==a$n && sum(b$KYNU)==a$positive
    },logical(1))))
    verify("No eligible dual-distance fit",!any(z$distance$direct_MG|z$distance$direct_PVM))
  }
  save_plotdata <- function(){
    dest <- file.path(out,"SourceData")
    write_table(profiles(z),"5a_profiles",dest)
    write_table(corr_xy(z),"5b_rank_coordinates",dest)
    write_table(windowHD(z),"5c_inset_source",dest)
    write_table(hitsHD(z),"5c_eight_detections",dest)
    write_table(scorePos(z),"5d_library_positions",dest)
    write_table(hexbins(z),"5e_hexagons_pt",dest)
    write_table(line_results(z),"5e_coefficients",dest)
    write_table(mix(z),"S5b_ten_donors",dest)
    write_table(linksSEA(z),"S5d_link_counts",dest)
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

  colors <- c(blue,violet)


  # 3. Linked donor profiles and the two coordinates of each program.
  qfmt <- function(v)formatC(v,digits=3,format="g",flag="#")
  h5 <- function(panel="both"){
    if(panel!="b"){
    titlep(4,9,"a","Within-donor differences in AD microglia",9.1)

    Tt(4,22,"ADAM − Homeo (log₂ units)",7,grey,TRUE)
    L(126,22,141,22,mute,1);Tt(145,22,"One donor",6.92,grey)
    L(219,22,234,22,blue,2.05);dia(226.5,22,2.5,blue)
    Tt(239,22,"Mean",6.9,ink,TRUE)
    a <- profiles(z)
    yy <- function(v) tr(v,c(-2,1.5),c(102,44))
    ticks <- -2:1
    for(i in 1:2){
      xs <- c(34,70,106,142)+149*(i-1)
      co <- colors[i];d <- a[a$cohort==cc[i],]
      C(mean(xs),34,c("FreshMG   ·   47 donors","PsychAD   ·   141 donors")[i],7.7,co,TRUE)
      bar(xs[2]-8,41,16,64,tint(teal,.07))
      L(xs[1]-7,yy(ticks),xs[4]+7,yy(ticks),rule,.52)
      L(xs,yy(-2),xs,yy(1.5),mute,.58)
      L(xs[1]-7,yy(0),xs[4]+7,yy(0),ink,.82,2)
      if(i==1) R(19,yy(ticks),dx(ticks),6.65,grey)
      for(k in seq_len(nrow(d))){
        v <- as.numeric(d[k,metric])
        pl(xs,yy(v),shade(co,c(.24,.102)[i]),.74)
      }
      e <- z$state[z$state$cohort==cc[i],]
      e <- e[match(metric,e$metric),]
      pl(xs,yy(e$avg),white,3.45);pl(xs,yy(e$avg),co,1.92)
      for(j in 1:4){
        dia(xs[j],yy(e$avg[j]),3.26,white)
        dia(xs[j],yy(e$avg[j]),2.46,co)
        col <- if(j==2)sea else ink
        C(xs[j],112,c("Recog.","Proteases","Acidif.","Gap")[j],6.7,col,TRUE)
        C(xs[j],123,pm(e$avg[j]),6.93,co,TRUE)
        C(xs[j],134,e$up[j],6.95,col,j==2)
      }
    }
    Tt(3,123,"Mean",6.28,grey,TRUE)
    Tt(3,134,"Δ > 0",6.38,grey,TRUE)
    L(160.8,29,160.8,137);separator(306,4,306,139)
    }
    if(panel=="a")return(invisible(NULL))
    titlep(313,9,"b","Correlations with ΔB",9.1)
    # A point is an outcome, not a donor. Both axes are adjusted r.
    Tt(313,22,"Partial rank r",7.05,grey,TRUE)
    R(505,22,sprintf("8 tests   ·   min BH q = %.3f",min(z$partial$q)),6.95,sea,TRUE)
    b <- corr_xy(z)
    x <- function(v)423+223*v
    y <- function(v)73-223*v
    xt <- c(-.3,0,.3);yt <- c(-.15,0,.15)
    L(x(xt),y(-.178),x(xt),y(.178),rule,.63)
    L(x(-.35),y(yt),x(.35),y(yt),rule,.63)
    L(x(0),y(-.178),x(0),y(.178),grey,.8,2)
    L(x(-.35),y(0),x(.35),y(0),grey,.8,2)
    C(x(xt),118,c("−0.3","0","+0.3"),6.6,grey)
    R(x(-.35)-3.6,y(yt),c("−0.15","0","+0.15"),6.53,grey)
    C(316,73,"PsychAD",7.23,violet,TRUE,rot=90)
    C(x(0),128.1,"FreshMG",7.23,blue,TRUE)
    C(410,137.6,"B = log₂[(NAMPT + 1) / (D + 1)]      D = (HAAO + QPRT) / 2",6.66,grey)
    for(j in 1:4){
      xp <- x(b$r_cells[j]);yp <- y(b$r_nuclei[j])
      co <- if(j==2)teal else ink
      if(j==2){pt(xp,yp,5.1,tint(teal,.12));pt(xp,yp,3,co,white,.82)}
      else pt(xp,yp,2.46,co,white,.75)
      xx <- c(xp-3,xp-6,xp-3,xp+5)[j]; ay <- c(yp-9,yp,yp+10,yp+2)[j]
      just <- c("right","right","right","left")[j]
      Tt(xx,ay,metric[j],7.08,co,TRUE,just)
      if(j==2)R(xx,ay+9.4,paste0("(",pm(b$r_cells[j]),", ",pm(b$r_nuclei[j]),")"),6.71,sea)
    }
    separator(4,143,506,143)
  }

  # Two overviews and a common-scale contact sheet of every detection.
  maps5 <- function(){
    titlep(4,154,"c","KYNU detection in human AD brain",9.15)
    R(506,154,"Visium HD   ·   13 tissue blocks   ·   29,645 cells",7.42,grey,TRUE)
    hits <- hitsHD(z)
    off <- c(4,115)
    for(i in 1:2){
      a <- z$map[z$map$fov==paste0("TMA_",i),]
      left <- off[i]
      C(left+c(55,42)[i],169,paste0("Array ",i,"   ·   ",format(nrow(a),big.mark=",")),7.13,ink,TRUE)
      x <- left+a$x*sc;y <- 176+a$y*sc
      mic <- a$type=="Microglia"
      pt(x[!mic],y[!mic],.5,"#C1CFD9")
      pt(x[mic],y[mic],.837,teal)
    }
    v <- windowHD(z);w <- 6*sc*1000
    C(277,169,"All eight detections   ·   6× detail",7.18,ink,TRUE)
    for(j in seq_len(nrow(hits))){
      hh0 <- hits[j,]
      mg <- hh0$type=="Microglia"
      ox <- off[match(hh0$fov,c("TMA_1","TMA_2"))]+hh0$x*sc
      oy <- 176+hh0$y*sc
      pt(ox,oy,3.15,NA,white,2.05);pt(ox,oy,3.11,NA,rust,1.12)
      if(mg)dia(ox,oy,1.95,teal) else pt(ox,oy,1,grey)
      lx <- ox+c(8.8,8,8,8,-8.4,8.3,8.6,8.4)[j]
      ly <- oy+c(-4,-2,1,0,2.5,4,4,3)[j]
      pt(lx,ly,4.16,white);C(lx,ly,j,6.85,rust,TRUE)
      cx <- 219.4+39.5*((j-1)%%4);cy <- if(j<=4)195 else 247
      d <- v[v$event==j,];ism <- d$type=="Microglia"
      xx <- cx+d$dx*6*sc;yy <- cy+d$dy*6*sc
      bar(cx-w/2,cy-w/2,w,w,"#F7F9FA")
      pt(xx[!ism],yy[!ism],.72,"#B2C4D1")
      pt(xx[ism],yy[ism],1.15,teal)
      bar(cx-w/2,cy-w/2,w,w,NA,if(mg)teal else mute,if(mg)1.15 else .63)
      pt(cx,cy,3.33,NA,white,2.4);pt(cx,cy,3.23,NA,rust,1.15)
      if(mg)dia(cx,cy,2.02,teal) else pt(cx,cy,1.21,grey)
      lab <- unname(c("Excitatory Neuron"="Exc","Oligodendrocytes"="Oligo",
             "Astrocytes"="Astro","Microglia"="Micro")[hh0$type])
      C(cx,cy+23.55,paste(j," ",lab),6.89,if(mg)sea else ink,TRUE)
    }
    L(196,165,196,279)
    L(357,165,357,297)
    pt(9,288,1.75,"#B1C5D0");Tt(15,288,"Other cells",6.91,grey)
    pt(71,288,1.84,teal);Tt(77,288,"Microglia",6.9,sea,TRUE)
    pt(126,288,2.8,white,rust,1.12);Tt(132,288,"KYNU+",6.9,rust,TRUE)
    Tt(202,288,"One KYNU UMI per marked cell",6.92,grey,TRUE)
    Tt(364,169,"Reconstructed cells",7.2,grey,TRUE);R(505,169,"KYNU+ / n",7.1,grey,TRUE)
    for(i in 1:4){
      u <- get1(z$detection,type=c("Microglia","Astrocytes","Oligodendrocytes","Excitatory Neuron")[i])
      yy <- 184+13*(i-1)
      if(i==1)bar(362,yy-6.3,144,12.6,tint(teal,.082))
      Tt(364,yy,c("Microglia","Astrocytes","Oligodendrocytes","Excitatory neurons")[i],7.07,if(i==1)sea else ink,i==1)
      R(505,yy,sprintf("%d / %s",u$positive,format(u$n,big.mark=",")),7.22,if(i==1)sea else ink,i==1)
    }
    L(363,232,506,232)
    Tt(364,241,"All cell types",7.48,ink,TRUE);R(505,241,"8 / 29,645",7.58,ink,TRUE)
    L(363,251,506,251)
    Tt(364,262,"Plaque and vessel distances",7.22,ink,TRUE)
    Tt(364,275,"Joint effects were not estimable.",7,rust,TRUE)
    Tt(364,287,"No linked plaque distances or PVM labels.",6.76,grey)
    separator(4,302,506,302)
  }


  mouse5 <- function(){
    titlep(4,313,"d","Protease scores in mouse microglia",8.98)
    pt(8,327,1.86,white,grey,.91);Tt(13,327,"Negative",6.95,grey,TRUE)
    pt(58,327,1.96,teal);Tt(63,327,"Positive",6.95,sea,TRUE)
    R(249,327,"Δ = positive − negative",6.96,grey,TRUE)
    g <- scorePos(z)
    for(i in 1:3){
      k <- studies[i];dx0 <- (i-1)*82
      a <- g[g$study==k,];b <- get1(z$ratios,study=k)
      cen <- 47+dx0
      if(i>1)L(dx0+4,335,dx0+4,474,rule,.64)
      C(cen,341,k,7.42,ink,TRUE)
      C(cen,352,c("Aβ42    ·    2 h","XO4    ·    5xFAD","XO4    ·    5xFAD")[i],6.77,grey)
      ticks <- list(c(7,7.6,8.2),c(11,11.6,12.2),c(7.5,8.5,9.5))[[i]]
      ty <- scoreY(ticks,i)
      L(26+dx0,ty,78+dx0,ty,rule,.63)
      R(23+dx0,ty,sprintf("%.1f",ticks),6.36,grey)
      for(j in 1:2){
        h <- a[a$group==c("negative","positive")[j],]
        co <- c(grey,sea)[j]
        pt(h$x_pt,h$y_pt,1.36,if(j==2)teal else white,co,.58)
        C(h$x0[1],419,paste0("n = ",nrow(h)),6.85,co,TRUE)
      }
      L(8+dx0,427,82+dx0,427,rule,.66)
      pr <- get1(z$cargo,study=k,metric="Proteases")
      ha <- get1(z$cargo,study=k,metric="HAAO")
      C(cen,437,paste0("Δ   ",pm(pr$effect)),8.04,sea,TRUE)
      C(cen,448,paste0("q = ",qfmt(pr$q)),6.97,sea,TRUE)
      Tt(dx0+8,460,"Haao",6.66,grey,FALSE,"left",TRUE)
      Tt(dx0+25.6,460,c("TPM","CPM","RPKM")[i],6.1,grey)
      R(dx0+82,460,pm(ha$effect),6.89,ink,ha$q<.05)
      Tt(dx0+8,471,"B",6.88,grey)
      R(dx0+82,471,pm(b$effect),6.93,ink)
    }
  }
  cell5 <- function(){
    separator(257,308,257,477)
    titlep(264,313,"e","Uptake of neuronal material",9.05)
    R(505,313,"165 donors",7.51,ink,TRUE)
    Tt(264,327,"Human iPSC-derived microglia-like cells   ·   219 line–pool records",6.99,grey,TRUE)
    pal <- c("#B8D8D4","#63B4A7",teal,ink)
    hex <- function(x,y,i,r=hexr){
      th <- (seq(30,330,60))*pi/180
      poly(x+r*cos(th),y+r*sin(th),pal[i],white,.39)
    }
    yk <- c(-2,0,2,4)
    L(289,hy(yk),393,hy(yk),rule,.64);L(hx(-1:1),333,hx(-1:1),402,rule,.64)
    C(hx(-1:1),407,dx(-1:1),6.55,grey);R(286,hy(yk),dx(yk),6.58,grey)
    C(270,368,"Uptake residual",6.96,grey,TRUE,rot=90)
    C(341,417,"B residual",6.91,grey,TRUE)
    dd <- hexbins(z)
    for(i in seq_len(nrow(dd)))hex(dd$x[i],dd$y[i],findInterval(dd$records[i],c(1,2,3,5)))
    res <- line_results(z)
    L(hx(-1),hy(-res$main[1]),hx(1),hy(res$main[1]),white,2.6)
    L(hx(-1),hy(-res$main[1]),hx(1),hy(res$main[1]),rust,1.47)
    for(j in 1:4){
      x <- c(290,311,334,363)[j];hex(x,428,j)
      Tt(x+4.6,428,c("1","2","3–4","5–9")[j],6.74,grey)
    }
    # Each line compares models of the same predictor. Endpoint labels
    # are displaced as needed for readability. No test of slope change.
    C(454,339,"Standardized β",7.12,ink,TRUE)
    xp <- 431;xe <- 485
    yy <- function(v)tr(v,c(-.5,1),c(413,349))
    L(xp,yy(c(-.5,0,.5,1)),xe+3,yy(c(-.5,0,.5,1)),rule,.56)
    L(xp,yy(0),xe+3,yy(0),grey,.7,2)
    Tt(xe+6,yy(c(-.5,0,.5,1)),c("−0.5","0","0.5","1"),6.4,grey)
    L(c(xp,xe),yy(-.5),c(xp,xe),yy(1),mute,.58)
    for(i in c(4,3,2,1)){
      co <- if(i==1)rust else if(i==2)teal else if(i==3)blue else if(i==4)violet else grey
      y1 <- yy(res$main[i]); y2 <- yy(res$extended[i])
      y0 <- c(382.5,407.4,368,356)[i]
      L(xp-6,y0,xp,y1,mute,.7)
      L(xp,y1,xe,y2,co,if(i==1)1.85 else 1.19)
      if(i==1){pt(xp,y1,1.7,co,white,.39);dia(xe,y2,2.23,co)}
      if(i!=1){L(xp-1,y1,xp+1.7,y1,co,1.03);L(xe-1,y2,xe+1.8,y2,co,1.10)}
      R(xp-8,y0,c("B","HAAO","QPRT","NAMPT")[i],6.38,co,TRUE,i%in%2:4)
    }
    C(xp,423,"Primary",6.91,grey,TRUE)
    C(xe,423,"Extended",6.91,grey,TRUE)
    L(264,435,505,435)
    Tt(264,443,"B model",6.98,grey,TRUE)
    C(379,443,"β [95% CI]",6.97,grey,TRUE)
    R(505,443,"Adjusted",6.9,grey,TRUE)
    lab <- function(a,b,c)paste0(pm(a)," [",pm(b),", ",pm(c),"]")
    for(i in 1:2){
      y <- 456+13*(i-1);co <- c(rust,ink)[i]
      Tt(264,y,c("Primary","Extended")[i],7.09,co,TRUE)
      C(379,y,if(i==1)lab(res$main[1],res$lo[1],res$hi[1]) else lab(res$extended[1],res$lower[1],res$upper[1]),7.16,co,TRUE)
      R(505,y,c(paste("Holm P ",sprintf("%.3f",res$adj[1])),paste("BH q ",sprintf("%.3f",res$q[1])))[i],7.04,co,TRUE)
    }
  }
  fig5 <- function(){h5();maps5();mouse5();cell5()}



  # 4. Plaque-zone contrasts. The same ten temporal donors are aligned in
  # the second strip of panel a and in b. All contrasts were archived.
  zone5 <- function(panel="both"){
    if(panel!="b"){
    titlep(4,9,"a","HAAO expression by plaque zone",9.02)

    separator(239,4,239,181)
    Tt(4,23,"Δ from distant tissue (log₂)",7.01,grey,TRUE)
    pt(122,23,1.82,white,grey,1);Tt(127,23,"Periplaque",6.78,grey)
    dia(182,23,2.3,teal);Tt(187,23,"Plaque",6.83,grey)
    for(i in 1:2){
      k <- c("GeoMx","LCM")[i];d <- z$haao[z$haao$study==k,]
      if(i==2)d <- d[match(mix(z)$donor,d$donor),]
      u <- get1(z$spatial,study=k,contrast="P_A")
      nn <- nrow(d); y0 <- c(35,107)[i]
      Tt(4,y0,c("Hippocampus   ·   GeoMx","Superior temporal gyrus   ·   LCM")[i],7.23,ink,TRUE)
      R(234,y0,sprintf("%d/%d higher",u$plus,u$n),7.08,sea,TRUE)
      yy <- function(z)tr(z,c(-1.25,1.05),c(y0+45,y0+6))
      L(19,yy(-1:1),234,yy(-1:1),rule,.51)
      R(15,yy(-1:1),c("−1","0","1"),6.66,grey)
      L(19,yy(0),234,yy(0),grey,.79,2)
      step <- 215/nn
      for(j in seq_len(nn)){
        x <- 19+(j-.5)*step; span <- .28*step
        yp <- yy(c(0,d$PP_A[j],d$P_A[j]))
        co <- if(d$P_A[j]>0)teal else blue
        if(j>1)L(x-.5*step,yy(1.02),x-.5*step,yy(-1.22),rule,.45)
        pl(c(x-span,x,x+span),yp,co,1.03)
        pt(x-span,yp[1],.62,grey)
        pt(x,yp[2],1.2,white,co,.91);dia(x+span,yp[3],1.76,co)
        if(i==2)C(x,y0+50,sprintf("%02d",j),6.28,grey)
      }
      fy <- y0+c(51,60)[i]
      Tt(4,fy,if(i==1)"Contact − far" else "Core − far",6.85,grey,TRUE)
      C(121,fy,paste0(pm(u$mean),"  [",pm(u$lo),", ",pm(u$hi),"]"),6.87,ink,TRUE)
      R(234,fy,paste("q =",sprintf("%.3f",u$q)),6.86,grey)
      if(i==1)L(4,96,234,96)
    }
    Tt(4,179,"One trace per donor",6.76,grey)
    R(234,179,"Mean Δ   [95% CI]",6.84,grey,TRUE)
    }
    if(panel=="a")return(invisible(NULL))
    titlep(246,9,"b","KYNU in laser-captured plaque cores",9.02)
    Tt(246,23,"Core − distant tissue (log₂)",6.92,grey,TRUE)
    R(505,23,"Same 10 temporal donors",7,grey,TRUE)
    a <- mix(z)
    Tt(247,36,"Donor",6.76,grey,TRUE)
    pt(285,36,1.87,ink);Tt(290,36,"Observed",6.86,ink,TRUE)
    bar(336,34,4,4,white,grey,.98);Tt(344,36,"Composition model",6.86,grey,TRUE)
    C(448,36,"Residual",6.88,grey,TRUE)
    xx <- function(v)tr(v,c(-.5,2.8),c(277,385))
    rr <- function(v)tr(v,c(-1.1,2.35),c(397,474))
    L(xx(0:2),43,xx(0:2),137,rule,.52)
    L(rr(-1:2),43,rr(-1:2),137,rule,.52)
    L(xx(0),43,xx(0),137,grey,.77,2);L(rr(0),43,rr(0),137,ink,.71)
    for(j in 1:10){
      y <- 48+(j-1)*9.36
      C(258,y,sprintf("%02d",j),6.68,ink,TRUE)
      obs <- xx(a$observed[j]);model <- xx(a$composition[j])
      L(277,y,385,y,rule,.4)
      L(obs,y,model,y,mute,1.62)
      bar(model-1.72,y-1.72,3.44,3.44,white,grey,1.02)
      pt(obs,y,2.01,ink,white,.46)
      val <- a$residual[j];co <- if(val>0)teal else blue
      bar(min(rr(0),rr(val)),y-2.32,abs(rr(val)-rr(0)),4.64,co)
      R(505,y,pm(val,2),6.88,co,TRUE)
    }
    C(xx(0:2),141,0:2,6.47,grey);C(rr(-1:2),141,dx(-1:2),6.47,grey)
    L(246,147,506,147)
    Tt(246,154,"Observed    +1.183  [+0.512, +1.854]",6.94,ink,TRUE)
    R(505,154,"9/10 higher",6.98,sea,TRUE)
    Tt(246,166,"Predicted    +0.947",6.95,grey,TRUE)
    R(505,166,"Residual    +0.236  [−0.444, +0.916]",6.91,ink,TRUE)
    Tt(246,179,"P = 0.00391",6.88,grey)
    R(505,179,"BH q     22 tests   0.043     72 tests   0.141",6.87,ink,TRUE)
    separator(4,187,506,187)
  }

  # RNA and KYNU count shares refer to the same two lineages.
  shares5 <- function(){
    titlep(4,197,"c","Microglial shares of RNA and KYNU counts",9.03)
    R(506,197,"Prefrontal cortex   ·   AD donors",7.21,grey,TRUE)
    Tt(4,210,"Higher KYNU CPM",6.9,grey,TRUE)
    pt(79,210,1.87,teal);Tt(84,210,"PVM",6.91,sea,TRUE)
    dia(111,210,2.3,blue);Tt(117,210,"Microglia",6.91,blue,TRUE)
    L(170,210,184,210,ink,1);Tt(189,210,"Equal CPM",6.9,ink)
    bar(276,207,6,6,tint(teal,.16),tint(teal,.42))
    Tt(286,210,"More KYNU counts in microglia with higher CPM in PVMs",6.98,ink)
    C(9,263,"KYNU counts (%)",7.03,grey,TRUE,rot=90)
    for(i in 1:4){
      bankCode <- c("M","R","VA","RS")[i]
      r <- subset(z$donorShare,bank==bankCode)
      u <- get1(z$yield,bank=bankCode,gene="KYNU")
      l <- 32+121.2*(i-1)
      C(l+49,222,paste0(c("MSSM","RADC","VA","RS")[i],"    n = ",u$n),7.38,ink,TRUE)
      xx <- function(a)tr(a,c(0,100),c(l,l+98))
      yy <- function(a)tr(a,c(0,100),c(297,229))
      poly(xx(c(50,100,100)),yy(c(50,50,100)),tint(teal,.125))
      tt <- c(0,50,100)
      L(xx(tt),yy(0),xx(tt),yy(100),rule,.6)
      L(xx(0),yy(tt),xx(100),yy(tt),rule,.6)
      L(xx(0),yy(50),xx(100),yy(50),mute,.65,2)
      L(xx(0),yy(0),xx(100),yy(100),grey,.89)
      C(xx(tt),304,tt,6.64,grey)
      R(l-3,yy(tt),tt,6.38,grey)
      hi <- r$pCPM>r$mCPM
      pt(xx(r$Mic_RNA[hi]),yy(r$Mic_UMI[hi]),1.67,shade(teal,.78),white,.38)
      for(t in which(!hi))dia(xx(r$Mic_RNA[t]),yy(r$Mic_UMI[t]),1.97,shade(blue,.83))
      Tt(l+3,238,sprintf("%d/%d",u$both,u$n),7.53,sea,TRUE)
      Tt(l+3,247,"in shaded area",6.43,grey)
      C(l+49,315,"RNA share (%)",6.83,grey,TRUE)
      # Two means, not paired sample sizes.
      Tt(l,328,"Observed KYNU",6.84,grey);R(l+98,328,sprintf("%.1f%%",u$mean),7.29,sea,TRUE)
      Tt(l,339,"Equal RNA",6.84,grey);R(l+98,339,sprintf("%.1f%%",u$equalRNA),7.1,ink,TRUE)
      L(l,321,l+98,321,rule,.6)
    }
    separator(4,346,506,346)
  }


  # Alluvial diagrams compare classifications, not chronological events.
  sea5 <- function(){
    titlep(4,357,"d","KYNU expression per unit RNA and total counts in SEA-AD",9)
    R(506,357,"55 donors in both regions",7.05,grey,TRUE)
    s <- linksSEA(z)
    for(i in 1:2){
      key <- c("SEA_MTG","SEA_DLPFC")[i]
      d <- s[s$region==key,]
      a <- get1(z$identity,key=key,scheme="main",cut=5)
      b <- c(4,262)[i]
      Tt(b,371,paste0(c("MTG","DLPFC")[i],"    n = ",a$n),7.67,ink,TRUE)
      R(b+243,371,paste0("Higher PVM-like CPM in ",a$plus,"/",a$n),7.01,sea,TRUE)
      x1 <- b+43;x2 <- b+200
      Tt(b,383,"Higher CPM",6.95,grey,TRUE)
      R(b+243,382,"More KYNU counts",6.95,grey,TRUE)
      one <- 51/a$n; gap <- 12
      pp <- d$donors[1];cross <- d$donors[3];mm <- d$donors[4]
      top <- 390;bot <- top+51+gap
      # Spacing is added between classes, never within a band.
      bnd <- function(a1,a2,h,col){
        if(h<=0)return()
        u <- seq(0,1,length.out=81);x <- x1+(x2-x1)*u
        y <- a1+(a2-a1)*u*u*(3-2*u)
        poly(c(x,rev(x)),c(y,rev(y)+h),col)
      }
      toM <- if(pp>0)top+one*pp+gap else top+gap
      bnd(top,top,pp*one,violet)
      bnd(top+pp*one,toM,cross*one,tint(teal,.33))
      bnd(bot-one*mm,bot-one*mm,mm*one,tint(blue,.47))
      bar(x1-4,top,4,(pp+cross)*one,teal)
      bar(x1-4,bot-mm*one,4,mm*one,blue)
      if(pp>0)bar(x2,top,4,pp*one,teal)
      bar(x2,toM,4,(cross+mm)*one,blue)
      L(x2,bot-mm*one,x1,bot-mm*one,white,.7)
      R(x1-7,top+one*(pp+cross)/2,paste0("P    ",pp+cross),7.4,sea,TRUE)
      R(x1-7,bot-mm*one/2,paste0("M    ",mm),7.4,blue,TRUE)
      Tt(x2+7,top+1,paste0("P    ",pp),7.35,sea,TRUE)
      Tt(x2+7,bot-one*(mm+cross)/2,paste0("M    ",mm+cross),7.4,blue,TRUE)
      C((x1+x2)/2,top+26,sprintf("%d / %d",cross,a$n),10.4,sea,TRUE)
      C((x1+x2)/2,top+37,"Higher P CPM and more M counts",6.97,ink,TRUE)
      C((x1+x2)/2,bot-mm*one/2,sprintf("%d   ·   M higher on both measures",mm),6.71,ink,TRUE)
    }
    L(254,365,254,457)
    bar(5,465.6,5,5,teal);Tt(14,468,"P    PVM-like nuclei",6.93,sea,TRUE)
    bar(103,465.6,5,5,blue);Tt(112,468,"M    Microglia-like nuclei",6.93,blue,TRUE)
    bar(232,465.6,5,5,violet);Tt(241,468,"P higher on both measures",6.86,grey)
    R(506,468,"Band width shows donor share",6.87,grey,TRUE)
  }
  figS5 <- function(){zone5();shares5();sea5()}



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
    write_table(data.frame(figure=c("Figure5","FigureS5"),width_mm=180,height_mm=170,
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
      export_plate("Figure5",fig5,ext)
      export_plate("FigureS5",figS5,ext)
    }
  }


  # 5b. Nine stand-alone vector panels for manuscript assembly.
  # Same point-space geometry as the full plates. No raster clipping.
  separate <- FALSE
  separator <- function(...)if(!separate)L(...)
  panel_exports <- function(){
    separate <<- TRUE
    on.exit(separate <<- FALSE,add=TRUE)
    target <- path_new(file.path(out,"Panels"))
    ps <- list("5a"=function()h5("a"),"5b"=function()h5("b"),
               "5c"=maps5,"5d"=mouse5,"5e"=cell5,
               "S5a"=function()zone5("a"),"S5b"=function()zone5("b"),
               "S5c"=shares5,"S5d"=sea5)
    origin <- data.frame(panel=names(ps),left=c(-1,308,0,0,260,0,242,0,0),
               top=c(-1,-1,144,303,303,-1,-1,188,347),
               width=c(306,203,511,254,251,238,269,511,511),
               height=c(143,145,157,176,176,188,188,158,131))
    for(i in seq_len(nrow(origin))){
      a <- origin[i,]
      path <- file.path(target,paste0("Fig",a$panel,".pdf"))
      cairo_pdf(path,width=a$width/72,height=a$height/72,family=fontname,bg=white,fallback_resolution=600)
      tryCatch({
        grid.newpage()
        pushViewport(viewport(x=unit(-a$left/72,"inches"),y=unit(1,"npc")+unit(a$top/72,"inches"),
                      just=c("left","top"),width=unit(W/72,"inches"),height=unit(H/72,"inches")))
        ps[[i]]()
        popViewport()
      },finally=dev.off())
      verify(paste("Individual PDF",a$panel),file.exists(path)&&file.size(path)>3000)
    }
    write_table(origin,"Panel_boxes_pt")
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
    pngs <- file.path(figs,c("Figure5_300dpi.png","FigureS5_300dpi.png"))
    verify("Word media",file.copy(pngs,file.path(md,c("image1.png","image2.png"))))
    fn <- file.path(word,"AD9_Stage6_5_v3_Result5.docx")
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
    panel_exports()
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


  index_hash <- "dc18cdeac75fc5d11e22931a792ddcf8"
  run()
})
