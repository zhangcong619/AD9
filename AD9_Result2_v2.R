# AD9  |  R source only  |  R02
# Local input directory: AD9_Result2_v2/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Result2_v2.zip
# Archive SHA-256: b64290619e919dd9b4b2aa4609752e035861f13825b419a6d9059165129b9914
# Original R SHA-256: 8973356151b2abfbe0afec8cd0f4d46eb50472e4e0441d7835fa849d426f13df
# Input files are external. Retain the complete, unmodified Inputs directory.
# ==============================================================================
# AD9  |  Result 2  |  Figure 2 and Supplementary Figure S2
# Stage 4.9 results. Frozen descriptive data. Rebuild, validate and export.
# Windows: save this script under E:/AD9/ and run in RStudio:
# source("E:/AD9/AD9_Result2_v2.R", encoding = "UTF-8")
# Regional points are reconstructed from archived counts. PFC coefficients are frozen.
# See AD9_Result2_v2/Audit/Source_manifest.csv for exact provenance.
# ==============================================================================
local({
  main <- function() {
    suppressPackageStartupMessages(library(grid))
    suppressPackageStartupMessages(library(stats))
    # AD9_ROOT is optional for portable execution. The requested default is E:/AD9/.
    root <- Sys.getenv("AD9_ROOT", unset = "E:/AD9/")
    if (!dir.exists(root)) stop("Missing root directory: ", root)
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    wd0 <- setwd(root)
    on.exit(setwd(wd0), add = TRUE)
    opt0 <- options(OutDec = ".", stringsAsFactors = FALSE, warn = 1)
    on.exit(options(opt0), add = TRUE)
    project <- file.path(root, "AD9_Result2_v2")
    input <- file.path(project, "Inputs")
  local_index <- file.path(input, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="baa05efd410ec3af2a47c74963492a61")
    stop("Input index differs from the frozen release: ", local_index, call.=FALSE)
    if (!all(capabilities(c("cairo", "png", "tiff"))))
      stop("An R build with Cairo, PNG and TIFF support is required.")
    read_in <- function(filename)
      utils::read.csv(file.path(input, filename), fileEncoding = "UTF-8-BOM",
                      check.names = FALSE, na.strings = c("NA",""), stringsAsFactors = FALSE)
    index <- read_in("MD5.csv")
    stopifnot(nrow(index) == 17L, !anyDuplicated(index$file),
              !any(grepl("[/\\\\]", index$file)), all(file.exists(file.path(input,index$file))))
    md <- unname(tools::md5sum(file.path(input, index$file)))
    if (!identical(md, index$md5))
      stop("Input differs from archive: ", paste(index$file[md != index$md5], collapse = ", "))
    base <- file.path(project, "Rebuild", format(Sys.time(), "%Y%m%d_%H%M%S"))
    out <- base
    k <- 0L
    while (dir.exists(out)) { k <- k + 1L; out <- paste0(base, "_", k) }
    dir.create(file.path(out, "Figures"), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(out, "Audit"), showWarnings = FALSE)
    if (!dir.exists(file.path(out, "Audit"))) stop("Output directory cannot be created.")
    write_audit <- function(x,nm) {
      utils::write.csv(x,file.path(out,"Audit",nm),row.names=FALSE,na="",fileEncoding="UTF-8")
    }
    checks <- data.frame(item=character(),status=character(),detail=character())
    verify <- function(item, value, detail="") {
      if (!length(value) || !isTRUE(all(value)))
        stop("Frozen-data audit failed: ",item," (",detail,")")
      checks <<- rbind(checks,data.frame(item=item,status="PASS",detail=detail))
    }
    verify("Input integrity", md==index$md5, "17 input files")

    # 1. Frozen ROSMAP estimates, gates, multiple-testing denominators and resampling.
    near <- function(a,b,tol=1e-8) length(a)==length(b) && !anyNA(c(a,b)) && max(abs(a-b)) < tol
    core <- read_in("Table_S7_Primary_contrasts.csv")
    pri <- read_in("Table_S38_Contrasts.csv")
    expr <- read_in("Table_S22_Expression_coverage.csv")
    branch <- read_in("02_Branch_effects_MIN20.csv")
    reg <- read_in("Table_S9_Regional_contrasts.csv")
    adj <- read_in("Regional_age_sex.csv")
    groups <- subset(read_in("06_Group_summary.csv"),min_nuclei==20)
    design <- subset(read_in("08_Design_QC.csv"),min_nuclei==20)
    tab65 <- subset(read_in("Table_S65_Design.csv"),model=="Pooled")
    fam <- read_in("14_Multiplicity_MIN20.csv")
    pfc <- subset(branch,group=="lateAD")
    pfc <- pfc[match(c("D34","D14","M3","M4","M1"),pfc$term),]
    sen <- subset(read_in("05_Sensitivity.csv"),group=="lateAD"&term%in%c("D34","D14"))
    rs <- subset(read_in("PFC_all_state_bootstrap.csv"),group=="lateAD"&term%in%c("D34","D14"))
    verify("Donors and nuclei",identical(groups$group,c("nonAD","earlyAD","lateAD")) &&
      near(groups$n,c(194,122,62)) && sum(groups$nuclei)==66102 && sum(groups$n)==378)
    verify("PFC design",design$rank==20 && design$n==378 && design$df==358 &&
      design$rank==tab65$rank && design$df==tab65$df && design$batches==15)
    verify("Primary contrast set",identical(core$term,c("D34","D14","I34","I14")) &&
      all(core$family_size==4) && identical(core$status,rep(c("ESTIMATED","NOT_ESTIMABLE"),each=2)))
    verify("Unavailable contrasts have no numeric substitute",all(is.na(core[3:4,c("p","q","lo","hi","beta")])))
    verify("Planned families",near(fam$planned_n[1:2],c(4,4)) && near(fam$estimable_n[1:2],c(2,3)))
    verify("All-state contrast identity",near(pfc$beta[1:2],pfc$beta[c(3,5)]-pfc$beta[4]))
    verify("PFC t intervals",near(pfc$lo,pfc$beta-qt(.975,pfc$df)*pfc$se) &&
      near(pfc$hi,pfc$beta+qt(.975,pfc$df)*pfc$se) && near(pfc$p,2*pt(-abs(pfc$beta/pfc$se),pfc$df)))
    for(nm in c("beta","se","lo","hi","p","q")) verify(paste("Table S7",nm),near(core[1:2,nm],pfc[1:2,nm]))
    verify("Rounded caption table S38",near(as.numeric(chartr("−","-",pri[1:2,3])),round(core$beta[1:2],3)) &&
      near(as.numeric(pri[1:2,5]),round(core$p[1:2],3)) && near(as.numeric(pri[1:2,6]),core$q[1:2]))
    for(F in c("Core4","Branches4")) {
      g <- pfc[pfc$family==F,]
      verify(paste(F,"BH"),near(p.adjust(g$p,"BH",n=4),g$q))
    }
    genes <- c("KYNU","HAAO","QPRT","NAMPT")
    scopes <- c("All","Paired_MG0","Paired_MG2")
    gates <- expr[expr$min_nuclei==20 & expr$gene%in%c("KMO",genes),]
    verify("Five genes in three scopes",nrow(gates)==15 &&
      all(gates$pass==(gates$total_count>=15 & gates$n_CPM_pass>=gates$required_n)))
    gate <- sapply(scopes,function(k) {
      h <- subset(gates,scope==k)
      c(M3=sum(h$pass[h$gene%in%c("KMO","KYNU","HAAO")]),M4=sum(h$pass[h$gene=="QPRT"]),
        M1=sum(h$pass[h$gene=="NAMPT"]))
    })
    verify("Component eligibility",near(as.numeric(gate),c(2,1,1,1,0,1,1,0,1)))
    verify("Retained upstream genes",setequal(subset(gates,scope=="All"&pass&branch=="M3")$gene,genes[1:2]))
    verify("Paired component failures",all(gate[1,2:3]<2) && all(gate[2,2:3]==0) && all(gate[3,2:3]==1))
    models <- c("MIN20","MIN50","MIN50_refit","Single_batch","No_batch","Plus_yield","Log_PMI")
    terms2 <- c("D34","D14")
    verify("PFC sensitivity dimensions",all(table(sen$analysis,sen$term)==1) &&
      setequal(models,sen$analysis) && nrow(sen)==14)
    verify("PFC sensitivity intervals",near(sen$lo,sen$beta-qt(.975,sen$df)*sen$se) &&
      near(sen$hi,sen$beta+qt(.975,sen$df)*sen$se) && all(sen$lo<0 & sen$hi>0))
    verify("PFC primary and high threshold",near(sen$beta[sen$analysis=="MIN20"],core$beta[1:2]) &&
      near(round(sen$beta[sen$analysis=="MIN50"],3),c(-.151,.046)))
    verify("Resampling intervals from frozen data",near(rs$estimate,core$beta[1:2]) && all(rs$valid==5000) &&
      all(rs$loo_n==378) && all(rs$boot_lo<0&rs$boot_hi>0))
    write_audit(gates,"Figure2a_gene_gates.csv")
    write_audit(data.frame(module=rownames(gate),gate,minimum=c(2,1,1)),"Figure2a_eligible_counts.csv")
    write_audit(pfc,"Figure2b_PFC.csv")
    write_audit(sen,"FigureS2a_specifications.csv")
    write_audit(rs,"FigureS2b_resampling.csv")
    # 2. Fixed reference scores reconstructed from 54 regional pseudobulk libraries.
    #    Archived edgeR TMM factors are kept. Prior count 2 is library-size scaled.
    samples <- read_in("Regional_inputs.csv")
    study <- c("GSE148822","GSE160936")
    regions <- list(c("OC","OTC"),c("SSC","EC"))
    ref <- read_in("01_Sun_reference.csv")
    tab <- read_in("16_Regional_scores.csv")
    dem <- read_in("04_Donors.csv")
    pathol <- read_in("Regional_pathology.csv")
    verify("Reference scale",identical(ref$variable,c(genes,"Mean_z_KYNU_HAAO")) &&
      all(ref$n_nonAD==194 & ref$sd>0))
    verify("Two regional series",nrow(samples)==54 && length(unique(samples$GSM))==54 &&
      length(unique(samples$donor_id))==27 && !any(samples$pathology_group=="CTR+"))
    verify("Region count and group integrity",all(table(samples$donor_id)==2) &&
      all(table(samples$accession)==c(30,24)) && !anyNA(samples[,c(genes,"library","TMM")]))
    # The full bundle includes the two source matrices for an optional second read.
    # The R script uses exactly the same four count columns plus original sizes.
    srcdir <- file.path(project,"Regional_source")
    full <- dir.exists(srcdir)
    if(full) {
      fmeta <- read.csv(file.path(srcdir,"Donor_region_metadata.csv"),stringsAsFactors=FALSE)
      fmeta <- fmeta[match(samples$GSM,fmeta$GSM),]
      verify("Metadata for all analyzed libraries",all(fmeta$donor_id==samples$donor_id &
        fmeta$accession==samples$accession & fmeta$region_code==samples$region_code &
        fmeta$pathology_group==samples$pathology_group & fmeta$age==samples$age & fmeta$sex==samples$sex) &&
        isTRUE(all.equal(fmeta$pTau_positive_cells_percent,samples$pTau)) &&
        isTRUE(all.equal(fmeta$amyloid_stained_area_percent,samples$Abeta)))
      for(a in study){
        h <- samples[samples$accession==a,]
        nm <- read.csv(file.path(srcdir,paste0(a,"_TMM.csv")),stringsAsFactors=FALSE)
        nm <- nm[match(h$GSM,nm$id),]
        X <- read.csv(file.path(srcdir,paste0(a,"_Main_raw_counts.csv.gz")),check.names=FALSE,stringsAsFactors=FALSE)
        verify(paste(a,"original counts"),all(vapply(genes,function(g)sum(X$symbol==g,na.rm=TRUE)==1,logical(1))) &&
          near(as.numeric(t(as.matrix(X[match(genes,X$symbol),h$GSM]))),as.numeric(as.matrix(h[,genes]))))
        verify(paste(a,"library sizes and archived factors"),near(colSums(X[,h$GSM]),h$library) &&
          near(nm$library,h$library) && near(nm$TMM,h$TMM))
        rm(X)
      }
    }
    restore <- function(h){
      eff <- h$library*h$TMM
      prior <- 2*eff/mean(eff)
      logCPM <- log2(1e6*(as.matrix(h[,genes])+prior)/(eff+2*prior))
      z <- sweep(sweep(logCPM,2,ref$center[1:4],"-"),2,ref$sd[1:4],"/")
      M3 <- (rowMeans(z[,1:2])-ref$center[5])/ref$sd[5]
      M4 <- z[,"QPRT"]; M1 <- z[,"NAMPT"]
      data.frame(series=h$accession,id=h$donor_id,region=h$region_code,
        group=ifelse(h$pathology_group=="AD","AD","Control"),age=h$age,sex=h$sex,
        M3,M4,M1,D34=M3-M4,D14=M1-M4,Abeta=h$Abeta,pTau=h$pTau)
    }
    regional <- do.call(rbind,lapply(study,function(a)restore(samples[samples$accession==a,])))
    verify("All 40 regional summaries",nrow(tab)==40 && all(vapply(seq_len(nrow(tab)),function(i){
      j <- tab[i,];v <- regional[regional$region==j$region & regional$group==j$group,j$term]
      near(c(length(v),mean(v),sd(v),median(v)),c(j$n,j$average,j$sd,j$median))
    },logical(1))))
    # 3. Reproduce the 12 primary and 12 archived age/sex HC3 fits, without adding tests.
    #    The second coefficient is AD minus control. Differences are within donor.
    hc3 <- function(y,X) {
      H <- solve(crossprod(X),t(X)); lev <- rowSums(X*t(H))
      stopifnot(qr(X)$rank==ncol(X),max(lev)<1)
      df <- nrow(X)-ncol(X); b <- as.numeric(H%*%y)
      e <- (y-drop(X%*%b))/(1-lev)
      se <- sqrt(sum((H[2,]*e)^2));ci <- qt(.975,df)*se
      c(beta=b[2],se=se,lo=b[2]-ci,hi=b[2]+ci,p=2*pt(-abs(b[2]/se),df),df=df)
    }
    both <- list();fits <- list();maxerr <- numeric()
    for(k in 1:2) {
      r <- regions[[k]];a <- study[k]
      x <- subset(regional,region==r[1]);u <- subset(regional,region==r[2])
      y <- u[match(x$id,u$id),]
      verify(paste(a,"same donors"),all(x$id==y$id & x$age==y$age & x$sex==y$sex & x$group==y$group))
      verify(paste(a,"AD and control counts"),near(c(sum(x$group=="AD"),sum(x$group=="Control")),
        if(k==1)c(10,5) else c(6,6)))
      both[[k]] <- data.frame(x[,c("series","id","group","age","sex")],
        D34_A=x$D34,D34_B=y$D34,D14_A=x$D14,D14_B=y$D14,
        D34=y$D34-x$D34,D14=y$D14-x$D14,Abeta=y$Abeta-x$Abeta,pTau=y$pTau-x$pTau)
      ad <- as.numeric(x$group=="AD")
      XX <- list(cbind(1,ad),cbind(1,ad,x$age-mean(x$age),as.numeric(toupper(substr(x$sex,1,1))=="M")))
      for(term in terms2)for(j in 1:3)for(h in 1:2) {
        cmp <- c(r,paste(r[2],"minus",r[1],sep="_"))[j]
        F <- if(h==1)reg else adj
        row <- F[F$term==term & F$comparison==cmp,]
        Y <- list(x[[term]],y[[term]],y[[term]]-x[[term]])[[j]]
        rr <- hc3(Y,XX[[h]])
        diff <- max(abs(rr-as.numeric(row[1,names(rr)])))
        maxerr <- c(maxerr,diff)
        verify(paste(row$model,term,cmp,"HC3"),nrow(row)==1 && diff<1e-8,
               sprintf("Max absolute deviation %.2g",diff))
        fits[[length(fits)+1]] <- data.frame(accession=a,comparison=cmp,term=term,model=row$model,
          as.list(rr),max_abs_diff=diff)
      }
    }
    pairs <- do.call(rbind,both)
    verify("Paired scores reconstruct primary contrasts",nrow(reg)==12 && nrow(adj)==12 &&
      all(reg$term==adj$term & reg$comparison==adj$comparison))
    verify("Regional BH family",near(p.adjust(reg$p,"BH",n=12),reg$q12) &&
      all(reg$q12>.05) && sum(reg$p<.05)==1)
    verify("Regional pointwise intervals",sum(reg$lo<0 & reg$hi>0)==11 &&
      all(subset(reg,kind=="Region",select=c(lo,hi))$lo<0) && all(reg$hi[reg$kind=="Region"]>0))
    verify("Age-adjusted BH family",near(p.adjust(adj$p,"BH",n=12),adj$q_sensitivity) && all(adj$lo<0&adj$hi>0))
    top <- which.min(reg$p)
    verify("Lowest nominal regional P",reg$term[top]=="D14" && reg$comparison[top]=="OTC_minus_OC" &&
      near(round(c(reg$beta[top],reg$lo[top],reg$hi[top],reg$p[top],reg$q12[top]),3),c(-.936,-1.722,-.150,.023,.278)))
    verify("Age- and sex-adjusted D14",near(round(c(adj$beta[top],adj$lo[top],adj$hi[top]),3),c(-.810,-2.168,.547)))
    verify("Donor age ranges",all(vapply(1:4,function(i){
      z <- pairs$age[pairs$series==dem$accession[i] & pairs$group==dem$group[i]]
      near(c(length(z),min(z),median(z),max(z)),unlist(dem[i,c("donors","age_min","age_median","age_max")]))
    },logical(1))))
    ranked <- reg[order(reg$p),];ranked$rank <- seq_len(nrow(ranked))
    ranked$BH_boundary <- .05*ranked$rank/nrow(ranked)
    write_audit(regional[,1:11],"Figure2cd_regional_scores.csv")
    write_audit(pairs[,c("series","id","group","D34_A","D34_B","D14_A","D14_B","D34","D14")],"Figure2cd_donor_pairs.csv")
    write_audit(reg,"Figure2e_primary_estimates.csv")
    write_audit(ranked,"Figure2e_BH_ranks.csv")
    write_audit(do.call(rbind,fits),"Regional_HC3_verification.csv")
    write_audit(dem,"FigureS2d_age.csv")
    write_audit(adj,"FigureS2e_adjusted_estimates.csv")
    # 4. Pooled ranks are descriptive. Inference is from the archived within-group tests.
    pd <- both[[2]]
    rhod <- data.frame(id=pd$id,group=pd$group)
    for(v in c(terms2,"Abeta","pTau")) rhod[[v]] <- rank(pd[[v]])
    verify("Regional pathology design",nrow(pathol)==4 && all(pathol$n==12 & pathol$valid_boot==20000) &&
      all(pathol$tiedX==0 & pathol$tiedY==0))
    for(i in 1:4) {
      n <- pathol[i,];u <- pd[[n$score]];v <- pd[[n$pathology]]
      pooled <- cor(u,v,method="spearman")
      wr <- cor(ave(u,pd$group,FUN=rank),ave(v,pd$group,FUN=rank))
      verify(paste(n$score,n$pathology,"pooled and within-group ranks"),
             near(c(pooled,wr),c(n$pooled_rho,n$within_rank_r)))
    }
    verify("BH for four within-group rank tests",near(p.adjust(pathol$p_within,"BH"),pathol$q_within))
    write_audit(pfc[3:5,],"FigureS2c_components.csv")
    write_audit(pathol,"FigureS2g_rank_statistics.csv")
    message("Maximum absolute discrepancy in regional HC3 checks: ",signif(max(maxerr),3))


    # 5. Graphic primitives. Coordinates are in 1/72-inch units from top left.
    #    All plates have the same width. Two plates retain the v4 palette and 18:17 aspect ratio.
    width_mm <- 180; height_mm <- 170
    # Both figures use the same 18:17 width:height ratio. Target size is in mm.
    W <- width_mm*72/25.4; H <- 478
    main_h <- supp_h <- height_mm*72/25.4
    verify("Print aspect ratio",abs(W/main_h - 18/17) < 1e-10 && main_h==supp_h)
    # Uniform scale for data glyphs and text. Distances and radii
    # scale together. Main labels use at least 6 points in the drawing.
    sc <- 1
    ink <- "#142F47"; grey <- "#3C566C"; line <- "#CEDAE0"; faint <- "#EFF4F6"
    teal <- "#007769"; dark <- "#006B60"; light <- "#DFF2EE"
    rust <- "#B63F23"; blue <- "#305F9A"; violet <- "#754E88"; white <- "#FFFFFF"
    colours <- c(blue,teal,violet)
    face <- Sys.getenv("AD9_FONT",unset="Arial")
    ux <- function(z) unit(z*sc,"bigpts")
    uy <- function(z) unit(1,"npc") - ux(z)
    txt <- function(x,y,s,size=8.6,col=ink,bold=FALSE,just="centre",italic=FALSE,rot=0) {
      ft <- if (bold && italic) "bold.italic" else if (bold) "bold" else if (italic) "italic" else "plain"
      grid.text(as.character(s),ux(x),uy(y),hjust=switch(just,left=0,right=1,centre=.5),
                vjust=.5,rot=rot,gp=gpar(fontfamily=face,fontface=ft,fontsize=max(6,sc*size),col=col,lineheight=1.06))
    }
    rect <- function(x,y,w,h,fill,edge=NA,lwd=.65,r=0) {
      gp <- gpar(fill=fill,col=edge,lwd=lwd)
      if(r>0) grid.roundrect(ux(x),uy(y),ux(w),ux(h),just=c("left","top"),r=ux(r),gp=gp)
      else grid.rect(ux(x),uy(y),ux(w),ux(h),just=c("left","top"),gp=gp)
    }
    dot <- function(x,y,r,fill,edge=NA,lwd=.8)
      grid.circle(ux(x),uy(y),r=ux(r),gp=gpar(fill=fill,col=edge,lwd=lwd))
    seg <- function(x1,y1,x2,y2,col=line,lwd=.85,dash=1)
      grid.segments(ux(x1),uy(y1),ux(x2),uy(y2),gp=gpar(col=col,lwd=lwd,lty=dash,lineend="butt"))
    path <- function(x,y,col=grey,lwd=1.25,tip=FALSE)
      grid.lines(ux(x),uy(y),arrow=if (tip) arrow(length=ux(3.7),type="closed",angle=24) else NULL,
                 gp=gpar(col=col,fill=col,lwd=lwd,lineend="butt",linejoin="round"))
    headp <- function(x,y,let,title) {
      txt(x,y-.3,let,10.9,teal,TRUE,"left")
      txt(x+11.3,y,title,8.7,ink,TRUE,"left")
    }
    commas <- function(z) format(z,big.mark=",",trim=TRUE,scientific=FALSE)
    new_page <- function() {
      grid.newpage()
      grid.rect(gp=gpar(fill=white,col=NA))
    }    # Helpers keep text, markers and linework in vector form in both figure PDFs.
    fmt <- function(x,d=3,plus=FALSE) {
      z <- formatC(x,digits=d,format="f",flag=if(plus)"+" else "")
      chartr("-","−",z)
    }
    prob <- function(x) ifelse(x>=.9995,"1.00",sub("^0","",fmt(x)))
    rng <- function(l,h,d=3) paste0("[",fmt(l,d),", ",fmt(h,d),"]")
    scaler <- function(from,to) function(z) to[1]+(z-from[1])*diff(to)/diff(from)
    diamond <- function(x,y,r,fill,edge=NA,lwd=.7) grid.polygon(
      ux(x+c(0,r,0,-r)),uy(y+c(-r,0,r,0)),gp=gpar(fill=fill,col=edge,lwd=lwd))
    marker <- function(x,y,group,r=2.2){
       if(group=="AD") diamond(x,y,r*1.24,rust,white,.55) else dot(x,y,r,blue,white,.55)
    }
    stripe <- function(y) seg(8,y,W-8,y,line,.73)
    whisk <- function(u,v,y,col=ink,h=1.65,lw=1.03){
      seg(u,y,v,y,col,lw);seg(u,y-h,u,y+h,col,.75);seg(v,y-h,v,y+h,col,.75)
    }
    keyc <- c(D34=teal,D14=rust)
    comps <- c("OC","OTC","OTC_minus_OC","SSC","EC","EC_minus_SSC")
    short <- sub("_minus_"," − ",comps)
    compare <- function(d,k,j) d[d$comparison==comps[k] & d$term==terms2[j],]

    # 5b. Alternative views of the same endpoints. The original component
    # definitions, HC3 standard errors, adjustment families and reference are fixed.
    # Evaluate the two-sided t compatibility function over candidate coefficients.
    # These curves are NOT distributions of donors or bootstrap estimates.
    evalcurve <- function(d,v) 2*pt(-abs((v-d$beta)/d$se),df=d$df)
    curves <- do.call(rbind,lapply(1:2,function(i){
      z <- pfc[i,]
      gridval <- sort(unique(c(seq(-.9,.72,length.out=325),z$beta,z$lo,0,z$hi)))
      data.frame(term=z$term,hypothesized_beta=gridval,two_sided_P=evalcurve(z,gridval))
    }))
    for(i in 1:2) {
      d <- pfc[i,]
      verify(paste("P-value function",d$term),near(evalcurve(d,c(d$lo,0,d$beta,d$hi)),c(.05,d$p,1,.05)))
    }
    write_audit(curves,"Figure2b_compatibility.csv")
    # Arrange donor columns by study, group, then D14 (B minus A) for readability.
    column_order <- pairs[order(pairs$series,pairs$group=="AD",pairs$D14,pairs$id),]
    column_order$label <- sprintf("%02d",seq_len(nrow(column_order)))
    verify("Single use of all pairs",nrow(column_order)==27 && !anyDuplicated(column_order$id) && setequal(pairs$id,column_order$id))
    verify("Two regional differences per donor",near(column_order$D14_B-column_order$D14_A,column_order$D14) &&
            near(column_order$D34_B-column_order$D34_A,column_order$D34))
    verify("Heatmap and difference scales",max(abs(column_order[,c("D34_A","D34_B","D14_A","D14_B")]))<5 &&
            min(column_order[,c("D34_A","D34_B","D14_A","D14_B")])> -2 && max(abs(column_order[,terms2]))<2.2)
    write_audit(column_order[,c("label","series","id","group","D34_A","D34_B","D14_A","D14_B","D34","D14")],
                "Figure2cd_ordered_donors.csv")
    # Reconstruct the frozen allocation check from Table S9 using the regional
    # script's original hexagon radius. These are descriptive reference clouds.
    # The observed P and BH q always come from the original HC3 fits.
    hexR <- .087
    hexbin <- function(dat) {
      u <- dat$D34;v <- dat$D14; dx <- sqrt(3)*hexR; dy <- 1.5*hexR
      x0 <- round(u/dx);y0 <- 2*round(v/(2*dy))
      x1 <- round(u/dx-.5)+.5;y1 <- 2*round((v/dy-1)/2)+1
      use0 <- (u-x0*dx)^2+(v-y0*dy)^2 <= (u-x1*dx)^2+(v-y1*dy)^2
      X <- dx*ifelse(use0,x0,x1);Y <- dy*ifelse(use0,y0,y1)
      stopifnot(all((X-u)^2+(Y-v)^2 <= hexR^2+1e-9))
      H <- aggregate(rep(1,length(u)),list(D34=X,D14=Y),sum)
      names(H)[3] <- "count"
      data.frame(series=dat$series[1],H,percent=100*H$count/nrow(dat))
    }
    alist <- hlist <- list()
    for(k in 1:2) {
      h <- both[[k]];n <- nrow(h);nAD <- sum(h$group=="AD")
      idx <- utils::combn(n,nAD); B <- ncol(idx)
      mat <- matrix(-1/(n-nAD),n,B)
      mat[cbind(as.vector(idx),rep(seq_len(B),each=nAD))] <- 1/nAD
      outmat <- t(mat)%*%as.matrix(h[,terms2])
      obs <- which(colSums(mat>0 & h$group=="AD")==nAD)
      verify(paste("Complete allocation space",study[k]),B==c(3003,924)[k] && length(obs)==1 &&
              max(abs(colSums(mat)))<1e-12)
      for(j in 1:2) {
        z <- compare(reg,3*k,j)
        verify(paste("Reproduced Table S9 allocation",study[k],terms2[j]),
               near(outmat[obs,j],z$beta) && B==z$allocations &&
               near(mean(abs(outmat[,j])>=abs(z$beta)-1e-10),z$fraction_extreme))
      }
      alist[[k]] <- data.frame(series=study[k],allocation=seq_len(B),observed=seq_len(B)==obs,outmat)
      hlist[[k]] <- hexbin(alist[[k]])
      verify(paste(study[k],"hexagonal bins"),sum(hlist[[k]]$count)==B && near(sum(hlist[[k]]$percent),100))
    }
    hex <- do.call(rbind,hlist);hexmax <- ceiling(max(hex$percent))
    write_audit(do.call(rbind,alist),"Figure2f_allocations.csv")
    write_audit(hex,"Figure2f_hexagons.csv")
    # Match secondary panels using numbers printed under the donor columns.
    rhod$label <- column_order$label[match(rhod$id,column_order$id)]
    write_audit(rhod,"FigureS2f_pooled_ranks.csv")
    verify("Pooled rank axes",all(vapply(rhod[c("D34","D14","pTau","Abeta")],function(v)setequal(v,1:12),logical(1))))
    # Model options are copied from the frozen Result2_Sun_PFC specification.
    design_order <- models[c(1,2,3,4,5,6,7)]
    design_changes <- data.frame(analysis=design_order,n=sen$n[match(design_order,sen$analysis)],
          nuclei50=c(0,1,1,0,0,0,0),refit=c(0,0,1,0,0,0,0),single=c(0,0,0,1,0,0,0),
          batch=c(1,1,1,1,0,1,1),yield=c(0,0,0,0,0,1,0),logPMI=c(0,0,0,0,0,0,1))
    verify("Model matrix aligns with estimates",near(design_changes$n,c(378,341,341,333,378,378,378)))
    write_audit(design_changes,"FigureS2a_design.csv")
    write_audit(column_order[,c("label","series","group","age")],"FigureS2d_ages_plotted.csv")
    poly <- function(x,y,fill,edge=NA,lwd=.6) grid.polygon(ux(x),uy(y),gp=gpar(fill=fill,col=edge,lwd=lwd,linejoin="round"))
    tint <- function(col,f=.2) rgb(t(col2rgb(col)*f+255*(1-f)),maxColorValue=255)
    link <- function(x0,y0,x1,y1,col,lwd=1.5){
      u <- seq(0,1,length.out=51)
      path(x0+(x1-x0)*u,y0+(y1-y0)*(3*u^2-2*u^3),col,lwd)
    }
    rampkey <- function(x,y,w,cols,h=5){
      n <- length(cols)
      for(i in seq_len(n))rect(x+(i-1)*w/n,y-h/2,w/n+.26,h,cols[i])
    }
    # Signed gradient is linear within each labelled interval and clips no observation.
    tilefun <- function(v){
      p <- colorRampPalette(c("#224984","#7FA8CE","#F6F8F8","#ECA886","#B73E24","#631D34"),space="Lab")(401)
      p[round(approx(c(-2,-1,0,1,2,5),seq(1,401,length.out=6),xout=v,rule=2)$y)]
    }
    cgroup <- c(Control=blue,AD=rust)
    regfmt <- function(v) chartr("-","−",as.character(v))
    message("Hex extent: ",max(abs(hex$D34))," / ",max(abs(hex$D14)),"   Max bin (%): ",max(hex$percent))


    # 6. Main figure. The left graph is a scoring definition, not a flux model.
    score_map <- function(){
      headp(8,10.6,"a","Transcripts defining each contrast")
      txt(9,24,"Gene",7.15,grey,TRUE,"left")
      for(j in 1:3)txt(c(56,79,102)[j],24,c("All","MG0","MG2")[j],6.9,grey,TRUE)
      txt(144,24,"Score",7.15,grey,TRUE)
      txt(211,24,"Contrast",7.15,grey,TRUE)
      gy <- c(37,52,67,85,103)
      sy <- c(55,80.5,103)
      cy <- c(56,94)
      gl <- c("KMO","KYNU","HAAO","QPRT","NAMPT")
      c3 <- c(teal,blue,rust)
      for(i in 1:5){
        y <- gy[i];cl <- c("#82939D",teal,teal,blue,rust)[i]
        if(i%%2==1)rect(8,y-6.45,105.5,12.9,faint,r=1.5)
        txt(9,y,gl[i],7.35,cl,TRUE,"left",TRUE)
        for(j in 1:3){
          z <- gates[gates$gene==gl[i]&gates$scope==scopes[j],]
          x <- c(56,79,102)[j]
          if(z$pass)dot(x,y,3.85,cl) else dot(x,y,3.23,white,"#8297A6",1)
        }
        if(i>1)link(114,y,144,sy[c(1,1,2,3)[i-1]],cl,1.35)
      }
      for(j in 1:2){
        y <- cy[j]
        for(k in 1:2){
          i <- if(k==1)c(1,3)[j] else 2
          y1 <- y+c(-6.4,6.4)[if(j==1)k else 3-k]
          link(144,sy[i],196,y1,c3[i],1.95)
          dot(177,y1+(sy[i]-y1)*.307,4.15,white,c3[i],.85)
          txt(177,y1+(sy[i]-y1)*.307,if(k==1)"+" else "−",8.5,c3[i],TRUE)
        }
        dot(211,y,16.55,white,keyc[j],.75)
        dot(211,y,14.7,keyc[j]);txt(211,y,terms2[j],8,white,TRUE)
      }
      for(i in 1:3) {
        dot(144,sy[i],11.3,c3[i],white,.95)
        txt(144,sy[i],c("M3","M4","M1")[i],7.75,white,TRUE)
      }
      dot(11,119,2.55,teal);txt(17,119,"Eligible",6.85,grey,FALSE,"left")
      dot(53,119,2.4,white,"#8297A6");txt(59,119,"Ineligible",6.85,grey,FALSE,"left")
      txt(231,119,"M3 requires ≥2 of 3 genes.",6.9,grey,FALSE,"right")
      txt(8,132,"I34 and I14 were not estimable in MG2 vs MG0.",7.2,ink,TRUE,"left")
    }
    pfc_curves <- function(){
      headp(243,10.6,"b","Adjusted lateAD − nonAD contrasts in the PFC")
      xpos <- c(245,310,379,502)
      for(i in 1:3) {
        dot(xpos[i]+2,23,2.45,colours[i])
        txt(xpos[i]+7,23,paste(groups$group[i],groups$n[i]),6.7,ink,TRUE,"left")
      }
      txt(502,23,"378 donors",7.0,grey,TRUE,"right")
      fx <- scaler(c(-.9,.72),c(269,501));fy <- scaler(c(0,1),c(82,34))
      for(v in c(-.8,-.4,0,.4)) {
        if(v!=0)seg(fx(v),34,fx(v),82,line,.45)
        txt(fx(v),88.2,if(v==0)"0" else fmt(v,1),6.55,grey)
      }
      for(p in c(.05,.5,1)){
        seg(269,fy(p),501,fy(p),if(p==.05)grey else line,.67,if(p==.05)2 else 1)
        txt(265,fy(p),c(".05",".5","1")[match(p,c(.05,.5,1))],6.6,grey,FALSE,"right")
      }
      txt(246,58,"Two-sided P",6.9,grey,TRUE,rot=90)
      for(i in 1:2){
        z <- curves[curves$term==terms2[i],]
        x <- fx(z$hypothesized_beta); y <- fy(z$two_sided_P)
        poly(c(x,rev(x)),c(y,rep(82,length(x))),adjustcolor(keyc[i],.115))
        path(x,y,keyc[i],1.75)
      }
      seg(269,82,501,82,grey,.6)
      seg(fx(0),31,fx(0),82,ink,.86,2)
      for(i in 1:2){
        z <- pfc[i,];cl <- keyc[i]
        dot(fx(0),fy(z$p),2.6,cl,white,.75)
        for(x in c(z$lo,z$hi))dot(fx(x),fy(.05),1.7,white,cl,.9)
      }
      txt(318,39,"D34",7.5,teal,TRUE)
      seg(329,39,357,39,teal,.85)
      txt(447,39,"D14",7.5,rust,TRUE)
      seg(410,39,435,39,rust,.85)
      txt(455,72,"P = .05",6.6,grey)
      txt(384,97.5,"Candidate group difference (score units)",6.85,grey)
      for(j in 1:5)txt(c(256,300,381,448,486)[j],108.5,c("Score","Estimate","95% CI","P","BH q")[j],6.95,grey,TRUE)
      for(i in 1:2){
        z <- pfc[i,];yy <- c(119,131)[i]
        rect(243,yy-5.15,259,10.3,tint(keyc[i],.087),r=.75)
        for(j in 1:5)txt(c(256,300,381,448,486)[j],yy,
            c(z$term,fmt(z$beta),rng(z$lo,z$hi),prob(z$p),prob(z$q))[j],7.3,if(j==1)keyc[i] else ink,j<=2)
      }
    }
    # Each donor occupies the identical x position throughout panels c and d.
    # A/B denote the first/second region of each series, respectively.
    tracks <- function(){
      headp(8,151,"c","Regional scores in 27 paired donors")
      txt(285,151,"Score",6.85,grey,TRUE,"right")
      rampkey(293,151,100,tilefun(seq(-2,5,length.out=101)),5.6)
      for(v in c(-2,0,2,5)){
        x <- 293+(v+2)/7*100
        seg(x,154,x,155.9,grey,.65)
        txt(x,160,regfmt(v),6.35,grey)
      }
      txt(502,151,"One column per donor",7.05,ink,TRUE,"right")
      U <- column_order
      wid <- 15.72
      X <- 63+(0:26)*wid+ifelse((1:27)>5,3,0)+ifelse((1:27)>15,8,0)+ifelse((1:27)>21,3,0)
      sections <- list(1:5,6:15,16:21,22:27)
      for(k in 1:2){
        z <- if(k==1)1:15 else 16:27
        xx <- mean(range(X[z])); yy <- 169
        txt(xx,yy,paste0(study[k],"    ·    A = ",regions[[k]][1],"     B = ",regions[[k]][2]),7.25,ink,TRUE)
        seg(min(X[z])-7.4,yy,xx-62,yy,line,1.05)
        seg(xx+62,yy,max(X[z])+7.4,yy,line,1.05)
      }
      txt(9,181,"Group",6.85,grey,TRUE,"left")
      for(ii in sections){
        g <- U$group[ii[1]]
        rect(X[min(ii)]-7.45,176,15.72*length(ii)-.8,10,cgroup[g],r=.8)
        txt(mean(X[ii]),181,paste0(g,"  (",length(ii),")"),7,white,TRUE)
      }
      YY <- c(193,204.25,217.5,228.75)
      for(i in 1:4){
        j <- ceiling(i/2)
        z <- U[[c("D34_A","D34_B","D14_A","D14_B")[i]]]
        for(k in 1:27)rect(X[k]-7.45,YY[i]-5.2,14.90,10.4,tilefun(z[k]))
        txt(46,YY[i],if(i%%2==1)"A" else "B",6.95,grey,TRUE)
        if(i%%2==1){
          txt(9,YY[i]+5.65,terms2[j],8.05,keyc[j],TRUE,"left")
          path(c(34,37,37,34),c(YY[i]-3,YY[i]-3,YY[i]+14,YY[i]+14),keyc[j],1.15)
        }
      }
      txt(9,241,"Donor",6.65,grey,TRUE,"left")
      for(i in 1:27) txt(X[i],241,U$label[i],6.5,cgroup[U$group[i]],TRUE)
      headp(8,252.7,"d","Within-donor differences")
      txt(175,253.5,"OTC − OC",7.2,ink,TRUE)
      txt(405,253.5,"EC − SSC",7.2,ink,TRUE)
      for(j in 1:2){
        base <- c(277,314)[j]
        v <- U[[terms2[j]]];scy <- 7.42
        txt(9,base,terms2[j],8.05,keyc[j],TRUE,"left")
        for(k in 1:4){
          ix <- sections[[k]]
          for(t in c(-2,0,2)){
            yy <- base-scy*t
            seg(X[min(ix)]-7.5,yy,X[max(ix)]+7.5,yy,if(t==0)"#79909E" else "#D8E2E5",if(t==0).75 else .55)
            if(k==1)txt(50,yy,regfmt(t),6.45,grey,FALSE,"right")
          }
        }
        for(i in seq_len(nrow(U))){
          y <- base-scy*v[i];col <- keyc[j]
          # Exact endpoints on a common scale. The cap remains visible for tiny values.
          rect(X[i]-5.7,min(base,y),11.4,abs(base-y),tint(col,if(v[i]<0).54 else .85))
          seg(X[i]-5.7,y,X[i]+5.7,y,col,1.1)
        }
      }
      txt(502,339,"Columns are ordered by D14 difference within each group.",6.9,grey,FALSE,"right")
      txt(9,339,"B − A in score units",6.9,grey,TRUE,"left")
    }
    regional_table <- function(){
      headp(8,358,"e","AD − control differences by region")
      txt(9,379,"Region",6.95,grey,TRUE,"left")
      for(j in 1:2){
        x <- 53+(j-1)*97
        txt(x+45,371,terms2[j],7.65,keyc[j],TRUE)
        txt(x+16.5,382,"Estimate",6.6,grey,TRUE)
        txt(x+64,382,"95% CI",6.65,grey,TRUE)
      }
      Y <- c(393,405.3,417.6,432.4,444.7,457)
      for(i in 1:6){
        y <- Y[i]
        if(i%%3==0)rect(8,y-5.9,239,11.8,faint)
        txt(8.5,y,short[i],6.95,ink,i%%3==0,"left")
        for(j in 1:2){
          x <- 53+(j-1)*97
          z <- compare(reg,i,j)
          v <- z$beta
          col <- tint(if(v<0)blue else rust,min(1,abs(v)*1.02+.04))
          rect(x,y-5.75,33,11.5,col,r=.75)
          txt(x+16.5,y,fmt(v),7.3,if(abs(v)>.55)white else ink,TRUE)
          txt(x+64,y,rng(z$lo,z$hi,3),6.58,ink,i%%3==0)
        }
      }
      seg(9,425,245,425,line,.7)
      txt(9,471,"D14, OTC − OC",7.05,rust,TRUE,"left")
      txt(245,471,sprintf("P = %s     BH q = %s (12 tests)",prob(reg$p[top]),prob(reg$q12[top])),7.05,ink,TRUE,"right")
    }
    joint_hex <- function(){
      headp(256,358,"f","Paired contrasts under label reassignment")
      hc <- function(v){
        pal <- colorRampPalette(c("#DEEEED","#9BD6CC","#40A9A0","#126D82","#102C4C"),space="Lab")(241)
        pal[1+round(240*sqrt(v/hexmax))]
      }
      txt(257,371,"Allocations per hexagon",6.8,grey,TRUE,"left")
      txt(347,371,"0",6.5,grey)
      rampkey(352,371,58,hc(seq(0,hexmax,length.out=81)),5.7)
      txt(415,371,paste0(hexmax,"%"),6.55,grey,FALSE,"left")
      diamond(458,371,3.15,rust,ink,.65);txt(465,371,"Observed",6.8,ink,TRUE,"left")
      for(k in 1:2) {
        a <- hlist[[k]];t <- 2*pi*(0:5)/6+pi/6
        cen <- c(327,448)[k]
        mult <- 26.35
        fx <- function(x)cen+mult*x
        fy <- function(y)423-mult*y
        txt(cen,383,paste0(short[3*k],"    ·    ",commas(sum(a$count))),7.15,ink,TRUE)
        rect(fx(-1.81),fy(1.31),3.62*mult,2.62*mult,"#F6F9FA")
        for(v in -1:1) {
          seg(fx(-1.81),fy(v),fx(1.81),fy(v),line,.6)
          seg(fx(v),fy(-1.31),fx(v),fy(1.31),line,.6)
          txt(fx(-1.81)-4,fy(v),regfmt(v),6.55,grey,FALSE,"right")
          txt(fx(v),462.6,regfmt(v),6.55,grey)
        }
        cols <- hc(a$percent)
        for(i in seq_len(nrow(a)))
          poly(fx(a$D34[i]+hexR*cos(t)),fy(a$D14[i]+hexR*sin(t)),cols[i],white,.22)
        obs <- alist[[k]][alist[[k]]$observed,]
        diamond(fx(obs$D34),fy(obs$D14),4.05,white,ink,.65)
        diamond(fx(obs$D34),fy(obs$D14),3.1,rust)
      }
      txt(259,423,"D14 effect",7.2,rust,TRUE,rot=90)
      txt(384,471.5,"D34 effect (AD − control)",7.1,teal,TRUE)
    }
    main_plate <- function(){
      new_page()
      score_map();seg(237,21,237,136,line,.65);pfc_curves()
      stripe(141.5);tracks();stripe(347.5)
      regional_table();seg(251,365,251,473,line,.65);joint_hex()
    }

    # 7. Supplement. Specifications, resampling, group overlap and rank profiles.
    spec_grid <- function() {
      headp(8,10.5,"a","PFC estimates across seven specifications")
      txt(9,24,"lateAD − nonAD",7,ink,TRUE,"left")
      dot(90,24,2.5,teal);txt(95,24,"D34",7.05,teal,TRUE,"left")
      diamond(123,24,3.2,rust);txt(129,24,"D14",7.05,rust,TRUE,"left")
      txt(278,24,"Vertical bars show 95% CIs",6.68,grey,FALSE,"right")
      y <- scaler(c(-.9,.70),c(94,33))
      x <- seq(87,264,length.out=7)
      rect(73,31,28,141,"#EAF5F3",r=1.3)
      for(t in c(-.8,-.4,0,.4)){
        seg(73,y(t),278,y(t),if(t==0)grey else line,if(t==0).75 else .53,if(t==0)2 else 1)
        txt(68,y(t),if(t==0)"0" else fmt(t,1),6.7,grey,FALSE,"right")
      }
      txt(9,42,"Adjusted",7.1,ink,TRUE,"left")
      txt(9,52,"difference",7.1,ink,TRUE,"left")
      rect(9,67,7,7,"#EAF5F3",teal,.5,r=.7)
      txt(19,70.5,"Primary",6.7,grey,FALSE,"left")
      dot(12.5,82.5,2.55,ink);txt(19,82.5,"Included",6.7,grey,FALSE,"left")
      for(i in 1:7) {
        for(j in 1:2){
          cc <- keyc[j]
          z <- sen[sen$analysis==design_order[i]&sen$term==terms2[j],]
          xx <- x[i]+c(-4.3,4.3)[j]
          seg(xx,y(z$lo),xx,y(z$hi),cc,1.15)
          for(v in c(z$lo,z$hi))seg(xx-2.1,y(v),xx+2.1,y(v),cc,.95)
          if(j==1)dot(xx,y(z$beta),2.83,cc,white,.67) else diamond(xx,y(z$beta),3.4,cc,white,.67)
        }
      }
      for(i in 1:7)txt(x[i],100,design_changes$n[i],7,if(i==1)teal else ink,TRUE)
      txt(9,100,"Donors",7.25,ink,TRUE,"left")
      Y <- 112+10.9*(0:5)
      lbl <- c("≥50 nuclei","Refit scale","One batch only","Batch terms","Log₂ yield","Log(1 + PMI)")
      for(j in 1:6){
        if(j%%2==1)rect(8,Y[j]-5,270,10,"#F0F4F7")
        txt(9,Y[j],lbl[j],6.95,ink,FALSE,"left")
      }
      for(i in 1:7){
        f <- as.vector(unlist(design_changes[i,3:8]))>0
        if(sum(f)>1)seg(x[i],min(Y[f]),x[i],max(Y[f]),if(i==1)teal else ink,1)
        for(j in 1:6){
          if(f[j])dot(x[i],Y[j],2.9,if(i==1)teal else ink,white,.49)
          else dot(x[i],Y[j],1.4,"#C4D2DB",white,.45)
        }
      }
    }
    resample_summary <- function(){
      headp(291,10.5,"b","Resampling 378 PFC donors")
      txt(292,24,"Bootstrap, 5,000 draws",6.9,grey,FALSE,"left")
      txt(501,24,"Leave one donor out",6.9,grey,FALSE,"right")
      # Numerical limits and a common horizontal scale; no synthetic replicates.
      for(i in 1:2){
        r <- rs[rs$term==terms2[i],];cc <- keyc[i]
        y <- c(46,75)[i]
        x <- scaler(c(-.70,.50),c(325,498))
        txt(292,y,terms2[i],7.8,cc,TRUE,"left")
        rect(x(r$boot_lo),y-5,x(r$boot_hi)-x(r$boot_lo),10,tint(cc,.16),r=1)
        rect(x(r$loo_min),y-5,x(r$loo_max)-x(r$loo_min),10,cc,r=.6)
        seg(x(0),y-6,x(0),y+6,grey,.75,2)
        diamond(x(r$estimate),y,3.42,ink,white,.85)
        txt(324,y-10.5,rng(r$boot_lo,r$boot_hi),7.15,cc,TRUE,"left")
        txt(500,y-10.5,rng(r$loo_min,r$loo_max),7.15,ink,FALSE,"right")
      }
      rect(292,87.5,7,6,tint(teal,.18));txt(303,90.5,"95% CI",6.9,grey,FALSE,"left")
      rect(343,87.5,7,6,teal);txt(353,90.5,"Deletion range",6.9,grey,FALSE,"left")
      diamond(428,90.5,3.2,ink);txt(435,90.5,"Full estimate",6.9,grey,FALSE,"left")
    }
    components <- function(){
      headp(291,110,"c","PFC component estimates")
      X <- c(301,347,407,462,492)
      for(j in 1:5)txt(X[j],123,c("Score","Estimate","95% CI","P","BH q")[j],6.8,grey,TRUE)
      for(i in 1:3){
        r <- pfc[i+2,];col <- c(teal,blue,rust)[i]; yy <- c(135,148,161)[i]
        rect(291,yy-5.65,22.5,11.3,col,r=1.15);txt(302,yy,r$term,7.15,white,TRUE)
        if(i%%2==1)rect(315,yy-5.65,187,11.3,faint)
        txt(X[2],yy,fmt(r$beta),7.2,col,TRUE)
        txt(X[3],yy,rng(r$lo,r$hi),6.9,ink)
        txt(X[4],yy,prob(r$p),7.05,ink)
        txt(X[5],yy,prob(r$q),7.05,ink,TRUE)
      }
    }
    age_mirror <- function(){
      headp(8,188,"d","Age distributions by group")
      marker(11,201,"Control");txt(17,201,"Control",6.95,ink,TRUE,"left")
      marker(61,201,"AD");txt(68,201,"AD",6.95,ink,TRUE,"left")
      rect(105,198,8,6,light,teal,.46);txt(117,201,"Age overlap",6.9,grey,FALSE,"left")
      xx <- scaler(c(60,92),c(14,193))
      for(i in 1:2){
        q <- both[[i]]
        base <- c(235,286)[i];group <- c("Control","AD")
        lo <- max(tapply(q$age,q$group,min));hi <- min(tapply(q$age,q$group,max))
        txt(9,base-20.5,study[i],7.25,ink,TRUE,"left")
        co <- if(lo==hi)paste0(lo," years only") else paste0(lo,"–",hi," years")
        txt(194,base-20.5,co,7,teal,TRUE,"right")
        rect(xx(lo)-2.7,base-13,xx(hi)-xx(lo)+5.4,30,light)
        for(v in seq(60,90,10))seg(xx(v),base-13,xx(v),base+17,line,.59)
        seg(10,base,195,base,"#71899B",.7)
        for(g in 1:2){
          vals <- q$age[q$group==group[g]]
          for(v in unique(vals))for(k in seq_len(sum(vals==v)))
             marker(xx(v),base+c(-1,1)[g]*(3.35+(k-1)*5.55),group[g],2.35)
        }
      }
      for(i in seq(60,90,10))txt(xx(i),309,i,6.8,grey)
      txt(103,319,"Age (years)   ·   Each point is one donor",6.88,grey)
    }
    paired_adjustment <- function(){
      headp(208,188,"e","Change after adjustment for age and sex")
      dot(212,201,2.65,white,ink,1.06);txt(218,201,"Primary",6.9,grey,FALSE,"left")
      diamond(261,201,3.02,ink);txt(267,201,"Adjusted",6.9,grey,FALSE,"left")
      txt(500,201,"AD − control in score units",6.95,grey,FALSE,"right")
      Y <- c(226,238.7,251.4,266,278.7,291.4)
      for(i in 1:6){
        if(i%%3==0)rect(208,Y[i]-6,294,12,faint)
        txt(209,Y[i],short[i],7.02,ink,i%%3==0,"left")
      }
      for(j in 1:2){
        base <- c(261,386)[j]
        fx <- scaler(c(-1,1),c(base,base+80))
        col <- keyc[j]
        txt(base+40,214,terms2[j],7.8,col,TRUE)
        txt(base+102,214,"Adj. β",6.9,grey,TRUE)
        for(v in c(-1,0,1)){
          seg(fx(v),220,fx(v),297,if(v==0)grey else line,.65,if(v==0)2 else 1)
          txt(fx(v),304,regfmt(v),6.6,grey)
        }
        for(i in 1:6){
          x1 <- fx(compare(reg,i,j)$beta);v <- compare(adj,i,j)$beta;x2 <- fx(v)
          # For small shifts, separate markers vertically without changing any beta.
          off <- if(abs(x2-x1)<5.7)2.45 else 0
          seg(x1,Y[i]-off,x2,Y[i]+off,col,1.6)
          dot(x1,Y[i]-off,2.2,white,col,1.05)
          diamond(x2,Y[i]+off,2.87,col,white,.55)
          txt(base+115,Y[i],fmt(v),7.05,ink,i%%3==0,"right")
        }
      }
      seg(209,258.7,501,258.7,line,.6)
      txt(209,318,"D14, OTC − OC",7.2,rust,TRUE,"left")
      txt(501,318,paste0("Adjusted estimate ",fmt(adj$beta[top]),"   (95% CI ",fmt(adj$lo[top])," to ",fmt(adj$hi[top]),")"),7.05,ink,TRUE,"right")
    }
    rank_paths <- function(){
      headp(8,338,"f","Donor ranks in GSE160936")
      txt(9,352,"EC − SSC",7,grey,TRUE,"left")
      marker(77,352,"Control");txt(83,352,"Control (6)",6.95,ink,TRUE,"left")
      marker(143,352,"AD");txt(149,352,"AD (6)",6.95,ink,TRUE,"left")
      txt(245,352,"Rank",6.95,grey,TRUE,"right")
      vars <- c("Abeta","D34","D14","pTau")
      X <- c(28,93,158,221)
      Y <- scaler(c(1,12),c(460,375))
      for(i in 1:4){
         txt(X[i],365,c("Aβ","D34","D14","p-tau")[i],7.6,c(ink,teal,rust,ink)[i],TRUE)
         seg(X[i],Y(1),X[i],Y(12),line,.9)
      }
      for(i in c(1,3,6,9,12)){
        seg(23,Y(i),228,Y(i),"#DDE6EA",.55,2)
        txt(240,Y(i),i,6.65,grey)
      }
      for(i in 1:12){
        ys <- Y(as.numeric(rhod[i,vars]))
        col <- cgroup[rhod$group[i]]
        for(j in 1:3) link(X[j],ys[j],X[j+1],ys[j+1],adjustcolor(col,.58),1.43)
      }
      for(i in 1:12){
        ys <- Y(as.numeric(rhod[i,vars]))
        for(j in 1:4)marker(X[j],ys[j],rhod$group[i],2.28)
        txt(14,ys[1],rhod$label[i],6.55,cgroup[rhod$group[i]],TRUE)
      }
      txt(9,472,"Left labels identify the same donors as in Figure 2c,d.",6.83,grey,FALSE,"left")
    }
    rank_tests <- function(){
      headp(259,338,"g","Pathology and score differences")
      txt(260,352,"Spearman ρ across all 12 donors",7.18,ink,TRUE,"left")
      txt(500,352,"20,000 resamples",6.9,grey,FALSE,"right")
      for(i in 1:4){
        r <- pathol[i,]
        x <- c(274,334,394,454)[i]
        col <- keyc[r$score]
        txt(x+10,366, paste(r$score,if(r$pathology=="Abeta")"· Aβ" else "· p-tau"),7,col,TRUE)
        X <- scaler(c(-1,1),x+c(-14,34))
        seg(x-14,380,x+34,380,line,.8)
        seg(X(0),373,X(0),386,grey,.65,2)
        rect(X(r$pooled_lo),376.6,X(r$pooled_hi)-X(r$pooled_lo),6.8,tint(col,.27),r=.85)
        dot(X(r$pooled_rho),380,2.8,col,white,.6)
        txt(x+10,393,fmt(r$pooled_rho),7.6,ink,TRUE)
        txt(x+10,404,rng(r$pooled_lo,r$pooled_hi,2),6.58,grey)
      }
      txt(260,416,"Shading shows 95% CIs on a scale from −1 to 1.",6.72,grey,FALSE,"left")
      seg(259,423,501,423,line,.61)
      txt(260,434,"Ranks within AD and control groups",7.18,ink,TRUE,"left")
      txt(501,434,"BH across 4 tests",6.9,grey,FALSE,"right")
      for(i in 1:4){
        r <- pathol[i,]
        x <- 284+60*(i-1)
        rect(x-25,443,57,24,faint,r=1.5)
        txt(x+3.5,449.5,paste0("r = ",fmt(r$within_rank_r)),6.95,grey)
        txt(x+3.5,460.25,paste0("q = ",prob(r$q_within)),7.45,ink,TRUE)
      }
    }
    supp_plate <- function(){
      new_page();spec_grid();resample_summary()
      seg(284,20,284,170,line,.68);seg(291,100,502,100,line,.68)
      components();stripe(177.5)
      age_mirror();seg(201,198,201,320,line,.66);paired_adjustment();stripe(327.5)
      rank_paths();seg(252,349,252,470,line,.67);rank_tests()
    }

    # 8. A separate numerical key. No new models or hypothesis tests.
    keypages <- function(){
      tabhead <- function(y,X,labels,align){
        rect(8,y-7,494,14,ink)
        for(j in seq_along(X))txt(X[j],y,labels[j],7,white,TRUE,align[j])
      }
      keyrow <- function(y,X,labs,align,weight=FALSE,cols=rep(ink,length(X))){
        for(j in seq_along(X))txt(X[j],y,labs[j],7.55,cols[j],weight,align[j])
      }
      new_page()
      txt(8,15,"Figure 2   /   Regional group estimates",12.3,ink,TRUE,"left")
      txt(501,15,"1  /  2",8,teal,TRUE,"right")
      txt(8,31,"AD minus control on the PFC reference scale. Each regional difference is computed within a donor before comparing groups.",7.7,grey,FALSE,"left")
      X <- c(12,77,146,207,257,332,389,443,495)
      just <- c("left","left","right","centre","right","right","centre","right","right")
      for(i in 1:2){
        y0 <- 51+(i-1)*185
        D <- if(i==1)reg else adj
        txt(8,y0,if(i==1)"Primary estimates" else "Adjusted for age and sex",9.2,dark,TRUE,"left")
        txt(501,y0,"Pointwise HC3 intervals     /     BH across 12 tests",7.15,grey,FALSE,"right")
        tabhead(y0+16,X,c("Series","Region","Score","β","SE","95% CI","df","P","BH q"),just)
        for(k in 1:nrow(D)){
          z <- D[k,]; y <- y0+29+(k-1)*12.15
          if(k%%2==1)rect(8,y-5.98,494,11.96,faint)
          if(k==7)seg(8,y-6.08,502,y-6.08,line,.85)
          vals <- c(z$accession,short[match(z$comparison,comps)],z$term,fmt(z$beta),fmt(z$se),
                    rng(z$lo,z$hi),z$df,prob(z$p),prob(if(i==1)z$q12 else z$q_sensitivity))
          keyrow(y,X,vals,just,FALSE,c(ink,ink,keyc[z$term],rep(ink,6)))
        }
      }
      seg(8,413,502,413,line)
      txt(8,426,"GSE148822",7.85,blue,TRUE,"left")
      txt(71,426,"10 AD and 5 control donors. OC, occipital cortex. OTC, occipitotemporal cortex.",7.7,ink,FALSE,"left")
      txt(8,441,"GSE160936",7.85,blue,TRUE,"left")
      txt(71,441,"6 AD and 6 control donors. SSC, somatosensory cortex. EC, entorhinal cortex.",7.7,ink,FALSE,"left")
      txt(8,461,"Each row uses both groups from one series. No regional data were pooled across studies.",7.6,grey,FALSE,"left")
      new_page()
      txt(8,15,"Figure 2c,d   /   Scores for each donor pair",12.3,ink,TRUE,"left")
      txt(501,15,"2  /  2",8,teal,TRUE,"right")
      txt(8,31,"The two scores share a QPRT reference. Differences use unrounded scores. Pair numbers match the donor columns in Figure 2c,d.",7.6,grey,FALSE,"left")
      X <- c(12,44,132,191,248,340,398,459);just <- c("left","left",rep("right",6))
      pal <- colorRampPalette(c(blue,"#FBFCFD",rust),space="Lab")(201)
      for(k in 1:2){
        r <- regions[[k]];y0 <- c(48,260)[k]
        txt(8,y0,study[k],8.3,ink,TRUE,"left")
        txt(173,y0,"D34   /   M3 − M4",8.2,teal,TRUE)
        txt(386,y0,"D14   /   M1 − M4",8.2,rust,TRUE)
        tabhead(y0+15,X,c("Pair","Group",r,paste(rev(r),collapse=" − "),r,paste(rev(r),collapse=" − ")),just)
        h <- column_order[column_order$series==study[k],]
        for(i in seq_len(nrow(h))){
          y <- y0+28+(i-1)*11.9
          if(i%%2==1)rect(8,y-5.9,494,11.8,faint)
          h1 <- h[i,]
          nums <- as.numeric(h1[,c("D34_A","D34_B","D34","D14_A","D14_B","D14")])
          for(j in c(3,6)) rect(X[j+2]-40,y-5.7,46,11.4,pal[101+round(nums[j]*30)])
          keyrow(y,X,c(h1$label,h1$group,fmt(nums)),just,FALSE,
                 c(grey,if(h1$group=="AD")rust else blue,rep(ink,6)))
        }
      }
      seg(8,436,502,436,line)
      txt(8,448,"Shaded columns show the second region minus the first. Blue indicates a negative difference and orange a positive one.",7.55,grey,FALSE,"left")
      txt(8,462,"The same color scale applies to both scores and both studies. Each donor contributes one pair.",7.55,grey,FALSE,"left")
    }
    companion <- function() {
      cairo_pdf(file.path(out,"Audit","Result2_Numerical_Key_v2.pdf"),width=W/72,
                height=main_h/72,family=face,bg="white",onefile=TRUE)
      on.exit(dev.off(),add=TRUE)
      keypages()
    }
    companion()


    # 9. Save all formats from the very same drawing functions. Files are
    # written to a fresh directory, leaving the delivered plates unchanged.
    render <- function(nm, type, draw, height_pt) {
      suffix <- switch(type, pdf=".pdf",svg=".svg",png="_300dpi.png",tiff="_600dpi.tiff")
      target <- file.path(out,"Figures",paste0(nm,suffix))
      if (type=="pdf") cairo_pdf(target,width=W/72,height=height_pt/72,family=face,
                                  bg="white",onefile=TRUE,fallback_resolution=600)
      if (type=="svg") svg(target,width=W/72,height=height_pt/72,family=face,onefile=TRUE,
                            bg="white")
      if (type=="png") png(target,width=round(W*300/72),height=round(height_pt*300/72),res=300,
                           bg="white",type="cairo",antialias="gray")
      if (type=="tiff") tiff(target,width=round(W*600/72),height=round(height_pt*600/72),res=600,
                             compression="lzw",bg="white",type="cairo",antialias="gray")
      on.exit(dev.off(),add=TRUE)
      draw()
      invisible(NULL)
    }
    for (format_id in c("pdf","svg","png","tiff")) {
      message("Writing ",format_id)
      render("Figure2_v2",format_id,main_plate,main_h)
      render("FigureS2_v2",format_id,supp_plate,supp_h)
    }
    # Cairo versions differ on the SVG root units. Set the physical canvas in
    # mm while keeping the original viewBox and uniform aspect-ratio scaling.
    for(svgfile in list.files(file.path(out,"Figures"),pattern="[.]svg$",full.names=TRUE)) {
      xml <- readLines(svgfile,warn=FALSE,encoding="UTF-8")
      tag <- grep("^<svg[[:space:]]",xml)
      if(length(tag)==1L && grepl('width="',xml[tag],fixed=TRUE) &&
            grepl('height="',xml[tag],fixed=TRUE) && grepl('viewBox=',xml[tag],fixed=TRUE)) {
        xml[tag] <- sub('width="[^"]+"',sprintf('width="%gmm"',width_mm),xml[tag])
        xml[tag] <- sub('height="[^"]+"',sprintf('height="%gmm"',height_mm),xml[tag])
        writeLines(xml,svgfile,useBytes=TRUE)
      } else warning("SVG size left at device default: ",basename(svgfile))
    }
    figs <- list.files(file.path(out,"Figures"),full.names=TRUE)
    verify("Four formats per figure",length(figs)==8 && all(file.info(figs)$size>1000))
    print_spec <- data.frame(figure=c("Figure 2","Figure S2"),width_mm=width_mm,height_mm=height_mm,
       aspect_ratio="18:17",width_300=round(width_mm*300/25.4),height_300=round(height_mm*300/25.4),
       width_600=round(width_mm*600/25.4),height_600=round(height_mm*600/25.4))
    write_audit(print_spec,"Print_dimensions.csv")
    write_audit(checks,"Checks.csv")
    write_audit(data.frame(file=basename(figs),bytes=file.size(figs),
                           md5=unname(tools::md5sum(figs))),"Rendered_files.csv")
    writeLines(c("AD9 / Result 2 v2 / Frozen Stage 4.9 data",
          paste("Requested font:",face), "Nominal size 180 by 170 mm for both figures. PDF uses integer points.",
          "Frozen PFC coefficients. Regional models verified with archived factors. No new comparisons.",
          capture.output(sessionInfo())),file.path(out,"Audit","Session.txt"))
    message("Passed: ",nrow(checks)," checks. Output: ",normalizePath(out,winslash="/"))
    invisible(out)
  }
  main()
})
