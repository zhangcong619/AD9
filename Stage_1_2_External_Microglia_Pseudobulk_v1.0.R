# AD9 | Upstream analysis source. Original figure numbers are local to this step.
# AD9 | Stage 1.2 | external microglia-enriched pseudobulk and exploratory panel
# Save in E:/AD9. In a fresh R session run
# source("E:/AD9/Stage_1_2_External_Microglia_Pseudobulk_v1.0.R", encoding="UTF-8")
# Single-process, no package installation. No Seurat/RPCA or Stage 1.0 rerun.
# Each cached GSM is keyed to the exact raw inputs, chosen barcodes and definitions.
local({
  root <- "E:/AD9"
  imp <- file.path(root,"10_External_GEO_Local_Import","20261216_163931")
  st0 <- file.path(root,"11_External_GEO_Celltype_Reconstruction_v1.0","20261216_184038")
  st1 <- file.path(root,"12_External_GEO_Reference_Guided_Annotation_v1.1")
  runs <- c(GSE148822="20261218_093714_GSE148822_Repair",GSE160936="20261217_001444")
  cohorts <- names(runs)
  stopifnot(dir.exists(root))
  out <- file.path(root,"13_External_Microglia_Pseudobulk_v1.0")
  cache <- file.path(out,"checkpoints")
  run <- file.path(out,paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
  tab <- file.path(run,"Share")
  dir.create(cache,recursive=TRUE,showWarnings=FALSE)
  if (!dir.create(tab,recursive=TRUE,showWarnings=FALSE)) stop("Cannot create unique run folder ",run)
  logmsg <- function(...) {
    line <- paste(format(Sys.time(),"%F %T"),"|",paste0(...,collapse=""))
    message(line)
    cat(line,"\n",file=file.path(tab,"Run_log.txt"),append=TRUE)
  }
  check <- function(test,...) if(!isTRUE(test)) stop(paste0(...,collapse=""),call.=FALSE)
  need <- function(x) check(all(file.exists(x)),"Missing input ",paste(x[!file.exists(x)],collapse=", "))
  readtab <- function(path,cols=NULL) {
    need(path)
    data.table::fread(file=path,select=cols,data.table=FALSE,showProgress=FALSE,
                      integer64="double",check.names=FALSE)
  }
  writeout <- function(x,nm) data.table::fwrite(x,file.path(tab,nm),na="NA",bom=TRUE)
  bind <- function(x) as.data.frame(data.table::rbindlist(x,use.names=TRUE,fill=TRUE))
  cellkey <- function(d) paste(d$accession,d$GSM,d$barcode,sep="|")
  # Expected per-GSM main counts and sums from the reviewed cluster metadata.
  frozen <- read.csv(text="GSM,n_main,preMT_UMI_expected
GSM4483339,2488,2643109
GSM4483340,2327,1889884
GSM4483341,1748,1582058
GSM4483342,516,693315
GSM4483343,2942,3661702
GSM4483344,2890,2933763
GSM4483345,6521,5167712
GSM4483346,3932,3208930
GSM4483347,2192,2605342
GSM4483348,161,955120
GSM4483349,5843,4547798
GSM4483350,5055,6674729
GSM4483351,3879,3585569
GSM4483352,5367,10011223
GSM4483353,5792,9681993
GSM4483354,5534,9779438
GSM4483355,4857,5915987
GSM4483356,5478,6135037
GSM4483357,2998,3643161
GSM4483358,4596,4826653
GSM4483359,523,1611152
GSM4483360,2834,6598929
GSM4483361,3737,6366231
GSM4483362,7103,7017738
GSM4483363,5678,5500601
GSM4483364,6716,7569898
GSM4483365,5583,9863219
GSM4483366,7500,15737687
GSM4483367,6337,9157463
GSM4483368,8118,9444446
GSM4483369,7707,12917215
GSM4483370,4011,8718500
GSM4483371,3190,3551669
GSM4483372,5971,6806764
GSM4483373,2565,4141677
GSM4483374,6527,9205116
GSM4886743,812,2819543
GSM4886744,1202,5022671
GSM4886745,783,3334416
GSM4886746,1219,3968253
GSM4886747,777,1962774
GSM4886748,384,1239957
GSM4886749,580,3289228
GSM4886750,403,980083
GSM4886751,1561,8419365
GSM4886752,593,2679678
GSM4886753,984,4158451
GSM4886754,1184,8053346
GSM4886755,952,7811277
GSM4886756,344,877688
GSM4886757,105,209586
GSM4886758,733,2115159
GSM4886759,1343,5279949
GSM4886760,694,3504445
GSM4886761,1163,3726265
GSM4886762,1746,6617179
GSM4886763,1490,7083371
GSM4886764,1061,5219039
GSM4886765,495,1994608
GSM4886766,587,2522842",stringsAsFactors=FALSE)
  frozen_panel <- strsplit("NAMPT NMNAT1 NMNAT2 NMNAT3 NAPRT NADSYN1 NMRK1 NMRK2 TDO2 IDO1 IDO2 AFMID KMO KYNU HAAO ACMSD QPRT CD38 BST1 PARP1 PARP2 PARP10 SIRT1 SIRT2 SIRT3 TXNRD1 TXNRD2 GSR GPX4 G6PD PGD NQO1 SOD2 NNT IDH1 IDH2 TREM2 TYROBP APOE CD36 MSR1 ITGAM ITGB2 FCER1G CD68 CTSD CTSB CTSL LAMP1 LAMP2"," ",fixed=TRUE)[[1]]
  # Reference signals are kept separate from the tested cell definitions.
  sets <- function(d,a) {
    k <- d$seurat_clusters
    s <- d$singlet
    if(a=="GSE148822") {
      core <- s & k==0
      return(cbind(Main=core,Feature500_2500=core & d$qc_nFeature_RNA_preMT>=500 &
                   d$qc_nFeature_RNA_preMT<=2500,PVM_reference=s & k==9))
    }
    core <- k %in% c(1,4)
    cbind(Main=s & core,C1_only=s & k==1,Expanded_C147=s & k %in% c(1,4,7),
          SourceQC_core=core,C7_reference=s & k==7,PVM_reference=s & k==16)
  }
  # Barcode lookup uses the original GSM and raw barcode including its suffix.
  locate <- function(path,want,n_expected) {
    con <- gzfile(path,"rt")
    on.exit(close(con))
    ans <- integer(length(want))
    offset <- 0L
    repeat {
      b <- readLines(con,n=200000L,warn=FALSE)
      if(!length(b)) break
      j <- match(b,want,nomatch=0L)
      ix <- which(j!=0L)
      jj <- j[ix]
      check(!anyDuplicated(jj) && !any(ans[jj]!=0L),"Duplicate selected barcode in ",path)
      ans[jj] <- offset+ix
      offset <- offset+length(b)
    }
    check(offset==n_expected && all(ans>0L),"Barcode count or match failed in ",path)
    ans
  }
  features <- function(path) {
    con <- gzfile(path,"rt")
    on.exit(close(con))
    f <- read.delim(con,header=FALSE,quote="",comment.char="",colClasses="character",
                    na.strings=character(),check.names=FALSE)
    check(ncol(f)>=2,"Missing gene ID or symbol in ",path)
    type <- if(ncol(f)>=3) f[[3]] else rep("Gene Expression",nrow(f))
    keep <- if(any(type=="Gene Expression")) type=="Gene Expression" else rep(TRUE,nrow(f))
    data.frame(feature_id=f[[1]],symbol=f[[2]],keep=keep,stringsAsFactors=FALSE)
  }
  triplet <- function(path) {
    con <- gzfile(path,"rt")
    on.exit(close(con))
    Matrix::readMM(con)
  }
  rebuild <- function(r,d,w,paths) {
    id <- r$GSM
    f <- features(paths[["features"]])
    check(nrow(f)==r$features,"Feature dimension failed for ",id)
    pos <- locate(paths[["barcodes"]],d$barcode,r$barcodes)
    # Subset triplet entries before converting to compressed sparse format.
    m <- triplet(paths[["matrix"]])
    check(inherits(m,"TsparseMatrix") && "x" %in% methods::slotNames(m) &&
          nrow(m)==nrow(f) && ncol(m)==r$barcodes,"Matrix format/dimension failed for ",id)
    lookup <- integer(ncol(m))
    lookup[pos] <- seq_along(pos)
    j <- lookup[m@j+1L]
    hit <- which(j>0L)
    v <- m@x[hit]
    check(length(v)>0 && all(is.finite(v) & v>=0 & v==floor(v)),"Non-count matrix in ",id)
    x <- Matrix::sparseMatrix(i=m@i[hit]+1L,j=j[hit],x=as.numeric(v),
                              dims=c(nrow(f),nrow(d)))
    rm(m,lookup,j,hit,v)
    x <- Matrix::drop0(x[f$keep,,drop=FALSE])
    f <- f[f$keep,c("feature_id","symbol"),drop=FALSE]
    rownames(f) <- NULL
    check(all(Matrix::colSums(x)==d$qc_nCount_RNA_preMT) &&
          all(Matrix::colSums(x>0)==d$qc_nFeature_RNA_preMT),
          "Per-nucleus UMI or feature check failed for ",id)
    counts <- as.matrix(x %*% (w*1.0))
    colnames(counts) <- colnames(w)
    rownames(counts) <- NULL
    check(all(colSums(counts)==as.numeric(crossprod(w*1.0,d$qc_nCount_RNA_preMT))),
          "Pseudobulk sums failed for ",id)
    list(features=f,counts=counts,n=colSums(w))
  }
  one <- function(r,d,manifest) {
    id <- r$GSM
    w <- sets(d,r$accession)
    take <- rowSums(w)>0
    d <- d[take,,drop=FALSE]
    w <- w[take,,drop=FALSE]
    fs <- c("matrix","features","barcodes")
    paths <- setNames(vapply(fs,function(nm) as.character(r[[paste0(nm,"_path")]]),""),fs)
    need(paths)
    mf <- manifest[manifest$GSM==id & manifest$accession==r$accession & manifest$component %in% fs,]
    check(nrow(mf)==3 && setequal(mf$component,fs),"Manifest mismatch for ",id)
    mf <- mf[match(fs,mf$component),]
    check(all(file.size(paths)==mf$bytes),"Input file size mismatch for ",id)
    sha <- vapply(paths,function(p) digest::digest(p,file=TRUE,algo="sha256",serialize=FALSE),"")
    check(all(tolower(mf$sha256)==sha),"SHA256 mismatch for ",id)
    key <- digest::digest(list("AD9-v1.0-raw",id,sha,d$barcode,d$qc_nCount_RNA_preMT,
                               d$qc_nFeature_RNA_preMT,w),algo="sha256")
    cf <- file.path(cache,paste0(id,"_",substr(key,1,18),".rds"))
    if(file.exists(cf)) {
      obj <- readRDS(cf)
      check(identical(obj$key,key) && identical(obj$n,colSums(w)) &&
            all(colSums(obj$counts)==as.numeric(crossprod(w*1.0,d$qc_nCount_RNA_preMT))),
            "Invalid checkpoint ",cf)
      logmsg(id," verified checkpoint reused")
      return(obj)
    }
    obj <- rebuild(r,d,w,paths)
    obj$key <- key
    tmp <- tempfile(tmpdir=cache)
    saveRDS(obj,tmp)
    check(file.rename(tmp,cf),"Cannot save checkpoint for ",id)
    logmsg(id," verified, main nuclei = ",obj$n[["Main"]])
    obj
  }
  # Exact unique symbol matches only. Preserve every source row in the full count output.
  indexGenes <- function(symbols,target) {
    n <- tabulate(match(symbols,target),nbins=length(target))
    i <- match(target,symbols)
    i[n!=1L] <- NA_integer_
    data.frame(gene=target,row=i,matches=n,
               mapping=ifelse(n==0,"ABSENT",ifelse(n>1,"AMBIGUOUS","UNIQUE")))
  }
  # Exploratory estimates only. At each region one observation per donor.
  # Delta is the difference between the two within-donor logCPM values.
  fitPanel <- function(a,def,b,md,ng,idx) {
    isA <- a=="GSE148822"
    ref <- if(isA) "CTR" else "Non-disease control"
    regs <- if(isA) c("OC","OTC") else c("SSC","EC")
    keep <- md$pathology_group %in% c(ref,"AD") & ng>=20
    dd <- md[keep,,drop=FALSE]
    i <- which(dd$region_code==regs[1])
    j <- which(dd$region_code==regs[2])
    check(length(i)==length(j) && setequal(dd$donor_id[i],dd$donor_id[j]),"Inconsistent pairing in ",def)
    j <- j[match(dd$donor_id[i],dd$donor_id[j])]
    check(all(dd$donor_id[i]==dd$donor_id[j]) &&
          all(dd$pathology_group[i]==dd$pathology_group[j]) &&
          all(dd$age[i]==dd$age[j]) && all(dd$sex[i]==dd$sex[j]),"Donor metadata mismatch")
    donor <- dd[i,,drop=FALSE]
    ad <- as.integer(donor$pathology_group=="AD")
    check(sum(ad)==(if(isA) 10 else 6) && sum(1-ad)==(if(isA) 5 else 6),"Wrong group sizes")
    age <- as.numeric(donor$age)-mean(as.numeric(donor$age))
    sex <- factor(donor$sex)
    check(identical(colnames(b),md$GSM),"Count metadata order mismatch")
    y <- edgeR::DGEList(counts=b[,keep,drop=FALSE])
    y <- edgeR::calcNormFactors(y,method="TMM")
    cpm <- edgeR::cpm(y,log=FALSE)
    L <- edgeR::cpm(y,log=TRUE,prior.count=2)
    tested <- function(h) rowSums(cpm[,h,drop=FALSE]>=1)>=3
    ok1 <- tested(i)
    ok2 <- tested(j)
    outList <- list()
    for(h in 1:3) {
      effect <- c(regs,paste0(regs[2],"_minus_",regs[1]))[h]
      eligible <- list(ok1,ok2,ok1 & ok2)[[h]]
      E <- switch(h,L[,i,drop=FALSE],L[,j,drop=FALSE],L[,j,drop=FALSE]-L[,i,drop=FALSE])
      colnames(E) <- donor$donor_id
      abundance <- if(h==3) rowMeans(L) else rowMeans(E)
      eligible <- eligible & is.finite(abundance) & apply(E,1,stats::var)>0
      check(sum(eligible)>100L,"Insufficient expressed genes for ",a," ",effect)
      for(adj in (if(def=="Main") c(FALSE,TRUE) else FALSE)) {
        design <- if(adj) model.matrix(~ad+age+sex) else model.matrix(~ad)
        check(qr(design)$rank==ncol(design) && nrow(design)==ncol(E),"Invalid design")
        fit <- limma::lmFit(E[eligible,,drop=FALSE],design)
        fit <- limma::eBayes(fit,trend=abundance[eligible])
        k <- match(idx$row,which(eligible))
        beta <- fit$coefficients[k,"ad"]
        se <- fit$stdev.unscaled[k,"ad"]*sqrt(fit$s2.post[k])
        ci <- stats::qt(0.975,df=fit$df.total[k])*se
        pv <- fit$p.value[k,"ad"]
        family <- if(def=="Main" && !adj) "MAIN" else if(adj) "AGE_SEX" else "CELL_DEFINITION"
        status <- ifelse(idx$mapping!="UNIQUE",idx$mapping,
                         ifelse(is.na(k),"LOW_CPM_OR_INVARIANT",ifelse(is.finite(pv),"TESTED","NONFINITE")))
        outList[[length(outList)+1L]] <- data.frame(accession=a,definition=def,
            contrast=effect,comparison=paste("AD vs",ref),family=family,n_AD=sum(ad),n_control=sum(1-ad),
            gene=idx$gene,annotation_marker=idx$gene %in% c("TREM2","TYROBP","FCER1G","ITGAM","MSR1"),
            status=status,log2_effect=as.numeric(beta),SE=as.numeric(se),
            lower95=as.numeric(beta-ci),upper95=as.numeric(beta+ci),p=as.numeric(pv),
            age_overlap_warning=isA,stringsAsFactors=FALSE)
      }
    }
    bind(outList)
  }
  adjust <- function(x) {
    x$q_family <- x$q_contrast <- NA_real_
    for(groups in list("family",c("family","accession","definition","contrast"))) {
      col <- if(length(groups)==1) "q_family" else "q_contrast"
      by <- do.call(paste,c(as.list(x[groups]),sep="|"))
      for(indices in split(seq_len(nrow(x)),by)) {
        use <- indices[x$status[indices]=="TESTED"]
        if(length(use)) x[[col]][use] <- p.adjust(x$p[use],method="BH",n=length(indices))
      }
    }
    x
  }
  # Small transient file test for the sparse reader and out-of-order barcode lookup.
  # No synthetic observation enters any saved matrix or statistical analysis.
  reader_test <- function() {
    p <- setNames(vapply(1:3,function(i) tempfile(fileext=".gz"),""),
                  c("matrix","features","barcodes"))
    on.exit(unlink(p))
    put <- function(file,txt) {
      con <- gzfile(file,"wt")
      on.exit(close(con))
      writeLines(txt,con)
    }
    put(p[1],c("%%MatrixMarket matrix coordinate integer general","3 3 4",
               "1 1 4","1 2 2","2 3 3","3 3 1"))
    put(p[2],c("X1\tA","X2\tB","X3\tMT-C"))
    put(p[3],c("b1","b2","b3"))
    x <- rebuild(list(GSM="reader_test",features=3,barcodes=3),
          data.frame(barcode=c("b3","b1"),qc_nCount_RNA_preMT=c(4,4),
                     qc_nFeature_RNA_preMT=c(2,1)),
          cbind(Main=c(TRUE,TRUE),Subset=c(TRUE,FALSE)),p)
    check(all(x$counts[,1]==c(4,3,1)) && all(x$counts[,2]==c(0,3,1)),
          "Sparse reader test failed")
    logmsg("Sparse reader self-test passed")
  }
  run_analysis <- function() {
    req <- c("data.table","R.utils","digest","Matrix")
    missing <- req[!vapply(req,requireNamespace,logical(1),quietly=TRUE)]
    check(!length(missing),"Missing package(s) ",paste(missing,collapse=", "))
    model_ok <- all(vapply(c("limma","edgeR"),requireNamespace,logical(1),quietly=TRUE))
    logmsg("Stage 1.2 started. Output ",run)
    reader_test()
    cw <- readtab(file.path(imp,"sample_donor_crosswalk.csv"))
    mf <- readtab(file.path(imp,"component_manifest.csv"))
    panel <- readtab(file.path(imp,"frozen_50gene_panel.csv"))$gene_symbol
    check(length(panel)==50 && setequal(panel,frozen_panel),"Frozen panel mismatch")
    panel <- frozen_panel
    check(nrow(cw)==60 && !anyDuplicated(cw$GSM) && setequal(cw$GSM,frozen$GSM) &&
          all(cw$matrix_integrity=="PASS") && setequal(cw$accession,cohorts) &&
          !anyDuplicated(cw[c("accession","donor_id","region_code")]) &&
          all(table(paste(cw$accession,cw$donor_id))==2),"Unexpected sample or donor design")
    cw <- cw[match(frozen$GSM,cw$GSM),,drop=FALSE]
    paths <- setNames(file.path(st1,unname(runs),paste0(cohorts,"_Cell_Metadata_with_Clusters.csv.gz")),cohorts)
    oldpath <- file.path(st0,"Cell_Metadata_Candidate_Annotations.csv.gz")
    need(c(paths,oldpath))
    hashes <- unname(tools::md5sum(c(paths,oldpath)))
    writeout(data.frame(input=c(paths,oldpath),md5=hashes),"Source_metadata_MD5.csv")
    check(identical(as.character(hashes),c("0bb4ab232cb2500bd84b054db168f37f","76a1b6447e2ff40399db46786582feed",
                             "b98aa80f4f5502351553968243606c86")),
          "Unexpected cell metadata version. Use the original unmodified .csv.gz files of the reviewed runs.")
    old <- readtab(oldpath,c("accession","GSM","barcode","nCount_RNA","nFeature_RNA","doublet_class"))
    check(nrow(old)==484377 && all(old$doublet_class=="singlet") && !anyDuplicated(cellkey(old)),
          "Stage 1.0 singlet set changed")
    expected <- list(GSE148822=c(Main=159216,Feature500_2500=136413,PVM_reference=9069),
                     GSE160936=c(Main=21195,C1_only=13184,Expanded_C147=26174,SourceQC_core=22118,
                                 C7_reference=4979,PVM_reference=527))
    ann <- list()
    design_rows <- list()
    for(a in cohorts) {
      d <- readtab(paths[[a]],c("accession","GSM","donor_id","brain_region","pathology_group",
                                 "barcode","seurat_clusters","qc_nCount_RNA_preMT","qc_nFeature_RNA_preMT"))
      u <- old[old$accession==a,,drop=FALSE]
      ix <- match(cellkey(d),cellkey(u))
      d$singlet <- !is.na(ix)
      ix2 <- ix[d$singlet]
      r <- cw[match(d$GSM,cw$GSM),]
      check(all(d$accession==a & r$accession==a & d$donor_id==r$donor_id &
                d$brain_region==r$brain_region & d$pathology_group==r$pathology_group) &&
            !anyDuplicated(cellkey(d)) && length(ix2)==nrow(u) &&
            all(d$qc_nCount_RNA_preMT[d$singlet]==u$nCount_RNA[ix2]) &&
            all(d$qc_nFeature_RNA_preMT[d$singlet]==u$nFeature_RNA[ix2]),
            "Metadata reconciliation failed for ",a)
      w <- sets(d,a)
      check(all(colSums(w)==expected[[a]]) && !any(w[,"Main"] & w[,"PVM_reference"]),
            "Wrong nucleus definitions for ",a)
      ann[[a]] <- split(d,d$GSM)
      for(id in names(ann[[a]])) {
        g <- ann[[a]][[id]]
        ww <- sets(g,a)
        ff <- frozen[frozen$GSM==id,]
        stopifnot(sum(ww[,"Main"])==ff$n_main,sum(g$qc_nCount_RNA_preMT[ww[,"Main"]])==ff$preMT_UMI_expected)
        design_rows[[id]] <- data.frame(accession=a,GSM=id,definition=colnames(ww),
                            nuclei=as.numeric(colSums(ww)),expected_UMI=as.numeric(crossprod(ww*1.0,g$qc_nCount_RNA_preMT)))
      }
      logmsg(a," singlet join checked. Main nuclei = ",sum(w[,"Main"]))
    }
    spec <- bind(design_rows)
    spec$MIN20 <- spec$nuclei>=20
    spec$MIN50 <- spec$nuclei>=50
    spec$MIN100 <- spec$nuclei>=100
    writeout(spec,"Inclusion_QC.csv")
    donor_table <- cw[,1:18]
    names(donor_table)[names(donor_table)=="annotation_status"] <- "original_import_annotation_status"
    writeout(donor_table,"Donor_region_metadata.csv")
    rm(old,d,u,r,w)
    invisible(gc())
    problems <- list()
    checks <- list()
    fits <- list()
    model_errors <- character()
    for(a in cohorts) {
      md <- cw[cw$accession==a,,drop=FALSE]
      ref <- NULL
      matrices <- list()
      nums <- list()
      for(i in seq_len(nrow(md))) {
        rr <- md[i,,drop=FALSE]
        id <- rr$GSM
        logmsg(a," ",i,"/",nrow(md)," ",id)
        obj <- tryCatch(one(rr,ann[[a]][[id]],mf),error=function(e) {
          logmsg("FAILED ",id," ",conditionMessage(e))
          problems[[id]] <<- data.frame(accession=a,GSM=id,reason=conditionMessage(e))
          writeout(bind(problems),"Failed_samples.csv")
          NULL
        })
        invisible(gc())
        if(is.null(obj)) next
        if(is.null(ref)) ref <- obj$features
        if(!identical(ref,obj$features)) {
          check(!anyDuplicated(ref$feature_id) && !anyDuplicated(obj$features$feature_id) &&
                setequal(ref$feature_id,obj$features$feature_id),"Incompatible feature IDs in ",id)
          ord <- match(ref$feature_id,obj$features$feature_id)
          check(identical(ref$symbol,obj$features$symbol[ord]),"Changed gene symbols in ",id)
          obj$counts <- obj$counts[ord,,drop=FALSE]
        }
        matrices[[id]] <- obj$counts
        nums[[id]] <- obj$n
        checks[[id]] <- data.frame(accession=a,GSM=id,definition=colnames(obj$counts),
             nuclei=as.numeric(obj$n),UMI=as.numeric(colSums(obj$counts)),
             genes_nonzero=as.numeric(colSums(obj$counts>0)),input_sha256="MATCH",
             preMT_UMI_and_features="MATCH",cache_key=obj$key)
        writeout(bind(checks),"Raw_matrix_QC.csv")
      }
      if(length(matrices)!=nrow(md)) next
      definitions <- colnames(matrices[[1]])
      geneIndex <- indexGenes(ref$symbol,panel)
      check(sum(geneIndex$mapping=="UNIQUE")>0,"No panel gene symbols in ",a)
      markerIndex <- indexGenes(ref$symbol,c("P2RY12","CSF1R","CX3CR1","TMEM119","GPR34","SALL1",
                    "AIF1","C1QA","CD163","MRC1","F13A1","LYVE1","STAB1","AQP4","GFAP","PLP1","GAD1","CLDN5"))
      allmarks <- list()
      allpanel <- list()
      for(nm in definitions) {
        b <- do.call(cbind,lapply(matrices,function(x) x[,nm]))
        colnames(b) <- names(matrices)
        ng <- vapply(nums,function(x) as.numeric(x[[nm]]),numeric(1))
        stopifnot(identical(colnames(b),md$GSM),all(b>=0),all(b==floor(b)),all(colSums(b)>0))
        data.table::fwrite(data.frame(ref,b,check.names=FALSE),
                   file.path(run,paste0(a,"_",nm,"_raw_counts.csv.gz")),compress="gzip")
        allpanel[[nm]] <- data.frame(definition=nm,geneIndex,b[geneIndex$row,,drop=FALSE],
                                     row.names=NULL,check.names=FALSE)
        cp <- sweep(b[markerIndex$row,,drop=FALSE],2,colSums(b),"/")*1e6
        allmarks[[nm]] <- data.frame(definition=nm,markerIndex,cp,row.names=NULL,check.names=FALSE)
        if(model_ok && !grepl("_reference$",nm)) {
          label <- paste(a,nm)
          logmsg("Exploratory donor models ",label)
          fits[[label]] <- tryCatch(fitPanel(a,nm,b,md,ng,geneIndex),error=function(e) {
            model_errors <<- c(model_errors,paste(label,conditionMessage(e)))
            logmsg("Model failed ",label," ",conditionMessage(e))
            NULL
          })
        }
      }
      writeout(bind(allpanel),paste0(a,"_Panel50_raw.csv"))
      writeout(bind(allmarks),paste0(a,"_Marker_CPM.csv"))
    }
    if(length(problems)) stop("Some inputs failed. See Failed_samples.csv. Rerun after correcting inputs. Successful samples are cached.")
    raw <- bind(checks)
    kk <- function(y) paste(y$accession,y$GSM,y$definition)
    ii <- match(kk(spec),kk(raw))
    check(!anyDuplicated(kk(raw)) && all(raw$UMI[ii]==spec$expected_UMI & raw$nuclei[ii]==spec$nuclei),
          "Final count reconciliation failed")
    if(!model_ok) return("COUNTS_ONLY - limma or edgeR unavailable")
    if(length(model_errors)) {
      writeLines(model_errors,file.path(tab,"Model_errors.txt"))
      return("COUNTS_ONLY - inspect Model_errors.txt")
    }
    stats <- bind(fits)
    check(nrow(stats)==1200 && sum(stats$family=="MAIN")==300,"Unexpected panel family size")
    stats <- adjust(stats)
    primary <- stats[stats$family=="MAIN",]
    writeout(primary,"Panel50_main.csv")
    writeout(stats[stats$family!="MAIN",],"Panel50_sensitivity.csv")
    writeout(stats[stats$gene=="NAMPT",],"NAMPT_all_contrasts.csv")
    writeout(as.data.frame(table(stats$accession,stats$family,stats$status),
                           responseName="n_rows"),"Testability.csv")
    logmsg("Testable main rows ",sum(primary$status=="TESTED"),"/300. Family BH <0.05 rows ",
           sum(primary$q_family<0.05,na.rm=TRUE))
    "COMPLETE - exploratory associations only"
  }
  finish <- function(status) {
    logmsg(status)
    writeLines(c(status,
       "Cohorts analysed separately. Donor is the unit. Counts include MT genes and retain raw feature rows.",
       "Main: GSE148822 C0, GSE160936 C1+C4, both intersected with matched Stage 1.0 singlets.",
       "GSE148822 uses EmptyDrops reanalysis. Its original read-level Abacus filter could not be reproduced.",
       "GSE148822 CTR+ is retained in counts and excluded from AD vs CTR. Ages barely overlap, confounding is substantial.",
       "Full counts are saved one directory above Share. Marker CPM is descriptive, blank mapping is not zero.",
       "If complete: TMM within cohort and definition, log2 CPM prior.count=2, limma trend across expressed genes.",
       "CPM >=1 in at least 3 donors for each relevant region, positive variance, unique symbol required.",
       "Region estimates compare AD vs controls. Delta compares within-donor OTC-OC or EC-SSC between groups.",
       "Main unadjusted. Age/sex model and alternative cell definitions are sensitivity analyses.",
       "Family BH over 300 main rows, 300 age/sex rows and 600 cell-definition rows separately, including untestable slots.",
       "q_contrast uses 50 planned slots. 95% intervals are pointwise. Marker overlap flagged. No causal or metabolic flux claims.",
       "All main samples pass MIN20/50/100. Identical sample sets do not constitute replication.",
       "If partial or failed, do not use incomplete comparisons. Correct inputs and source again to use cached counts."),
       file.path(tab,"RUN_SUMMARY.txt"))
    writeLines(capture.output(sessionInfo()),file.path(tab,"sessionInfo.txt"))
    oldwd <- setwd(tab)
    on.exit(setwd(oldwd))
    files <- list.files(".",full.names=FALSE)
    prefix <- if(startsWith(status,"COMPLETE")) "Stage_1_2_Review" else "Stage_1_2_Diagnostics"
    target <- file.path(run,paste0(prefix,".zip"))
    zipped <- FALSE
    if(requireNamespace("zip",quietly=TRUE)) {
      zipped <- tryCatch({zip::zipr(target,files=files); file.exists(target)},error=function(e) FALSE)
    }
    if(!zipped) {
      target <- file.path(run,paste0(prefix,".tar.gz"))
      utils::tar(target,files=files,compression="gzip",tar="internal")
    }
    message("Review package: ",target)
  }
  result <- tryCatch(run_analysis(),error=function(e) paste("FAILED -",conditionMessage(e)))
  finish(result)
  if(startsWith(result,"FAILED")) stop(result,call.=FALSE)
  invisible(result)
})
