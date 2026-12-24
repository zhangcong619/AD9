# AD9 | Upstream source | AD9_Regional_Pathology.R
# AD9 | Supplemental diagnostic specified in Stage 2.0, p.13
# Exploratory only. No inference on amyloid clearance, flux or mediation.
# Base R >=4.1, no package or data download required.
# Unzip all files into E:/AD9/ then source("E:/AD9/AD9_Regional_Pathology.R", encoding="UTF-8")
local({
  path <- tryCatch(sys.frame(1)$ofile, error=function(e) NULL)
  arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
  home <- if (!is.null(path)) dirname(normalizePath(path)) else if (length(arg)) dirname(normalizePath(sub("^--file=","",arg[1]))) else getwd()
  root <- Sys.getenv("AD9_PATHCHECK_DIR",unset=home)
  raw <- read.csv(file.path(root,"pairs.csv"),stringsAsFactors=FALSE)
  stopifnot(nrow(raw)==12L, !anyNA(raw), all(is.finite(as.matrix(raw[,-1]))),
            !anyDuplicated(raw),sum(raw$diagnosis=="AD")==6,sum(raw$diagnosis=="Control")==6)
  out <- tempfile(paste0("Pathology_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_"),tmpdir=root)
  stopifnot(dir.create(out,recursive=TRUE))
  # EC = entorhinal cortex, SSC = somatosensory cortex. Each row contains one donor.
  # Precalculated frozen main-definition scores: D34 = M3 - M4, D14 = M1 - M4.
  # pTau = % positive cells, Abeta = % area positive for amyloid.
  group <- raw$diagnosis
  parts <- split(seq_along(group),group)
  nm <- c("D34","D14","Abeta","pTau")
  D <- sapply(nm,function(z) raw[[paste0(z,"_EC")]]-raw[[paste0(z,"_SSC")]])
  stopifnot(!anyNA(D),all(apply(D,2,sd)>0))
  stopifnot(all(abs(colMeans(D[group=="AD",1:2])-colMeans(D[group=="Control",1:2])-c(-.36,-.04))<.006))
  write.csv(data.frame(group,D),file.path(out,"Paired_differences.csv"),row.names=FALSE)
  # Pooled Spearman for description. Bootstrap 20,000 whole donors within diagnosis.
  # Conditional test: centre ranks calculated separately in each diagnosis.
  # Enumerate 6! x 6! assignments, moving the pathology row as one unit.
  # Assumes exchangeability within each diagnosis under the null, not adjusted for RIN etc.
  perm <- function(v) {
     if(length(v)==1L) return(matrix(v,1,1))
     do.call(rbind,lapply(v,function(u) cbind(u,perm(v[v!=u]))))
  }
  P <- perm(1:6)
  stopifnot(nrow(P)==720,nrow(unique(P))==720)
  nestedRank <- function(x,g) ave(x,g,FUN=function(w) rank(w)-mean(rank(w)))
  sr <- function(x,y) cor(x,y,method="spearman")
  sw <- function(x,y,g) cor(nestedRank(x,g),nestedRank(y,g))
  exact <- function(x,y) {
     score <- lapply(parts,function(idx){
       a <- rank(x[idx])-3.5
       b <- rank(y[idx])-3.5
       as.numeric(matrix(b[P],nrow(P),ncol(P)) %*% a)
     })
     obs <- sum(nestedRank(x,group)*nestedRank(y,group))
     mean(abs(outer(score[[1]],score[[2]],"+"))>=abs(obs)-1e-12)
  }
  set.seed(20261220)
  idx <- replicate(20000L,unlist(lapply(parts,function(k) sample(k,length(k),replace=TRUE)),use.names=FALSE))
  # Re-rank the observations including any ties in each resample.
  replicates <- vapply(seq_len(ncol(idx)),function(b){
    Y <- D[idx[,b],,drop=FALSE]
    as.vector(suppressWarnings(cor(Y[,1:2],Y[,3:4],method="spearman")))
  },numeric(4))
  spec <- expand.grid(score=nm[1:2],pathology=nm[3:4],stringsAsFactors=FALSE)
  results <- do.call(rbind,lapply(1:4,function(i){
    x <- D[,spec$score[i]]; y <- D[,spec$pathology[i]]
    loo <- sapply(seq_along(x),function(j) c(sr(x[-j],y[-j]),sw(x[-j],y[-j],group[-j])))
    ci <- quantile(replicates[i,],c(.025,.975),na.rm=TRUE,names=FALSE)
    data.frame(spec[i,],n=length(x),tiedX=sum(duplicated(x)),tiedY=sum(duplicated(y)),
      pooled_rho=sr(x,y),pooled_lo=ci[1],pooled_hi=ci[2],valid_boot=sum(is.finite(replicates[i,])),
      loo_min=min(loo[1,]),loo_max=max(loo[1,]),within_rank_r=sw(x,y,group),
      within_loo_min=min(loo[2,]),within_loo_max=max(loo[2,]),p_within=exact(x,y))
  }))
  results$q_within <- p.adjust(results$p_within,"BH",n=4)
  print(results,digits=4,row.names=FALSE)
  write.csv(results,file.path(out,"Regional_pathology.csv"),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(out,"R_session.txt"))
  # One page showing the four exploratory tests. No regression line.
  grDevices::pdf(file.path(out,"Regional_pathology.pdf"),8.5,7.97,useDingbats=FALSE)
  tryCatch({
    ink <- "#183246"; muted <- "#496071"; blue <- "#286097"; rust <- "#B95327"
    par(mfrow=c(2,2),oma=c(4.5,1,4.2,1),mar=c(4.25,4.6,3.65,1.15),
        cex=1,fg=ink,col.axis=muted,col.lab=ink,las=1,bty="n",mgp=c(2.35,.55,0),tcl=-.24)
    for(i in 1:4){
      score <- spec$score[i]; pa <- spec$pathology[i]
      x <- D[,pa]; y <- D[,score]
      plot(x,y,type="n",xlab=if(pa=="Abeta") "Amyloid-positive area (percentage points)" else "pTau-positive cells (percentage points)",
        ylab=paste(score,"score difference"),cex.lab=.92,cex.axis=.86,xaxs="r",yaxs="r",
        ylim=extendrange(D[,score],f=.07),xlim=extendrange(c(0,x),f=.05))
      abline(v=0,h=0,lty=2,col="#97AEB6")
      points(x,y,pch=ifelse(group=="Control",21,24),bg=ifelse(group=="Control",blue,rust),col="white",cex=1.55)
      mtext(sprintf("%s   %s and %s",letters[i],score,if(pa=="Abeta") "amyloid burden" else "pTau burden"),
            side=3,line=2.03,adj=0,font=2,cex=1.04,col=ink)
      mtext(sprintf("Within-group rank r = %+.2f     BH q = %.3f",results$within_rank_r[i],results$q_within[i]),
            side=3,line=.50,adj=0,cex=.87,col=muted)
    }
    mtext("Regional differences in microglial scores and pathology",3,outer=TRUE,adj=.035,line=2.20,font=2,cex=1.21,col=ink)
    mtext("GSE160936   /   12 paired donors   /   Entorhinal minus somatosensory cortex on both axes",3,outer=TRUE,adj=.04,line=.67,cex=.94,col=muted)
    mtext("Blue circles   Control (6)",1,outer=TRUE,line=.55,adj=.04,font=2,cex=.93,col=blue)
    mtext("Orange triangles   AD (6)",1,outer=TRUE,line=.55,adj=.51,font=2,cex=.93,col=rust)
    mtext("Ranks calculated within diagnosis. All 518,400 permutations per test. BH adjustment across four tests.",1,outer=TRUE,line=2.0,adj=.04,cex=.88,col=muted)
    mtext("Regional staining measures tissue burden. These data do not measure clearance rates.",1,outer=TRUE,line=3.18,adj=.04,cex=.88,col=muted)
  },finally=dev.off())
  message("Output: ",out)
})
