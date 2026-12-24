# AD9  Stage 2.1B | 公共文件复核。与 ROSMAP 分析相互独立，不需要扩展包。
# source("E:/AD9/Stage2_1_Public_Audit.R",encoding="UTF-8")
# 从 NCBI GEO 及 PMC Open Access 下载指定公开文件。仅用于资格核查，不合并、拟合或筛阳性。
local({
go<-function(){
 op<-options(timeout=max(300,getOption("timeout")),stringsAsFactors=FALSE)
 on.exit(options(op))
 root<-Sys.getenv("AD9_ROOT","E:/AD9");stopifnot(dir.exists(root))
 base<-file.path(root,"20_Stage2_1_Public_Eligibility_v1.0")
 store<-file.path(base,"cache");dir.create(store,recursive=TRUE,showWarnings=FALSE)
 out<-file.path(base,paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
 stopifnot(dir.create(out,showWarnings=FALSE))
 wr<-function(x,f)write.csv(x,file.path(out,paste0(f,".csv")),row.names=FALSE,fileEncoding="UTF-8")
 rec<-read.table(header=FALSE,sep="|",col.names=c("item","md5","url"),text="
2|5dd787d47ac026bfb03bd9cf33cee3f1|https://pmc-oa-opendata.s3.amazonaws.com/PMC13396677.1/41467_2026_74037_MOESM9_ESM.xlsx
3|9c07a535e443bc32615678b134035ea7|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE229nnn/GSE229418/suppl/GSE229418_norm_countsXde.txt.gz
4|1d3d48470a341d756e3055853a4d1b4c|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113539/suppl/GSE113539_rawCounts.txt.gz
8|735dc4342782f4810361fe6dc4debcbd|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165306/suppl/GSE165306_Bulk_counts.csv.gz
9|7e7458cc64d75c93f3529935745dc8b2|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165306/suppl/GSE165306_Bulk_microglia_covariates.csv.gz
11|9ab29a8eb8da27331b5ea9bfac24f9d3|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE327nnn/GSE327618/suppl/GSE327618_genes.count_table.integer.GEO_renamed.txt.gz
17|8c13a3cf9ab677c2df99c7ab8075a7b3|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE290nnn/GSE290076/suppl/GSE290076_expression_mouse.tsv.gz
18|817749d522a9b633eedf73f78c6f751c|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE290nnn/GSE290076/suppl/GSE290076_samples_description_barcode.tsv.gz
19|648c5bcf0aba7653c2ec728ecf731239|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE331nnn/GSE331306/suppl/GSE331306_BULK-RNA-seq_Processed_data_file.xlsx
20|0411abe5d95b0590659e602dd2c06692|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205803/suppl/GSE205803_matrix_raw.tpm.txt.gz
21|6a9876a68e7bcf36f4aa458ab0785a6e|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE331nnn/GSE331306/soft/GSE331306_family.soft.gz
22|4f8ce94cb96d41aff1485b3f3e4c8e1c|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE331nnn/GSE331294/soft/GSE331294_family.soft.gz
23|28060f69c335fa1342a4bb2088bb764d|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE327nnn/GSE327618/soft/GSE327618_family.soft.gz
24|6761955de9c06c380353fe229afa6068|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE229nnn/GSE229418/soft/GSE229418_family.soft.gz
25|8ae93b79cdfd44c2d9359c127e42632f|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165306/soft/GSE165306_family.soft.gz
26|80aa5d80406491f812b8ce9004652d11|https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113539/soft/GSE113539_family.soft.gz
")
 rec$file<-basename(rec$url)
 fetch<-function(i){
   dest<-file.path(store,rec$file[i])
   ok<-function(p)file.exists(p)&&isTRUE(unname(tools::md5sum(p))==rec$md5[i])
   if(ok(dest))return("verified")
   if(file.exists(dest))return("cached checksum mismatch; preserved")
   tmp<-tempfile(tmpdir=store);on.exit(unlink(tmp))
   for(attempt in 1:2){
     rc<-try(download.file(rec$url[i],tmp,mode="wb",quiet=TRUE,method="libcurl"),silent=TRUE)
     if(isTRUE(rc==0)&&ok(tmp)&&file.rename(tmp,dest))return("verified")
   }
   "retrieval failed or source changed"
 }
 rec$status<-vapply(seq_len(nrow(rec)),fetch,"")
 wr(rec,"Public_file_manifest")
 avail<-function(i)all(rec$status[match(i,rec$item)]=="verified")
 path<-function(i)file.path(store,rec$file[match(i,rec$item)])
 txt<-function(i){f<-gzfile(path(i),"rt",encoding="UTF-8");on.exit(close(f));readLines(f,warn=FALSE)}
 mat<-function(i,sep="\t"){
   f<-gzfile(path(i),"rt",encoding="UTF-8");on.exit(close(f))
   read.table(f,header=TRUE,sep=sep,quote="\"",comment.char="",check.names=FALSE)
 }
 # 只解析已校验的两个 XLSX 文件中的确定单元格。不用 Excel，不预设不同实验的行号可配对。
 xml<-function(i,member){
   m<-unzip(path(i),list=TRUE);n<-m$Length[match(member,m$Name)]
   con<-unz(path(i),member,open="rb");on.exit(close(con))
   z<-rawToChar(readBin(con,"raw",n=n));Encoding(z)<-"UTF-8";z
 }
 val<-function(x,cell){
   tag<-paste0('<c r="',cell,'"[^>]*><v>([^<>]+)</v>')
   m<-regmatches(x,regexec(tag,x,perl=TRUE))[[1]]
   stopifnot(length(m)==2L);as.numeric(m[2])
 }
 if(avail(2)){
   a<-xml(2,"xl/worksheets/sheet3.xml")
   dat<-do.call(rbind,lapply(1:2,function(k)do.call(rbind,lapply(1:4,function(j){
     r<-c(33,42)[k]+j
     loc<-paste0(LETTERS[3:8],r)
     data.frame(source="PMC13396677",sheet="Fig.3",panel=c("3G","3H")[k],cell=loc,
                assay=c("Fluorescence","ELISA")[k],time_h=c(0,3,6,9)[j],group=rep(c("WT","CD31(+/-)"),each=3),
                experiment=rep(1:3,2),relative_signal=unname(vapply(loc,function(b)val(a,b),numeric(1))))
   }))))
   stopifnot(nrow(dat)==48,all(is.finite(dat$relative_signal)))
   summary<-aggregate(relative_signal~assay+group+time_h,dat,mean)
   start<-subset(summary,time_h==0);names(start)[4]<-"baseline_mean"
   summary<-merge(summary,start[,c("assay","group","baseline_mean")],by=c("assay","group"),sort=FALSE)
   summary$fraction_of_own_group_t0<-summary$relative_signal/summary$baseline_mean
   # 这是群组均值之比，不报告降解速率或 P 值；两种方法不算两次独立重复。
   wr(dat,"CD31_signal_by_experiment");wr(summary,"CD31_signal_by_time")
 }
 gene<-c("Kynu","Haao","Qprt","Nampt")
 if(avail(c(19,21))){
   ann<-txt(21)
   code<-sub("^.*Library name: ","",grep("^!Sample_description = Library name:",ann,value=TRUE))
   gsm<-sub("^.*= ","",grep("^!Sample_geo_accession",ann,value=TRUE))
   stopifnot(identical(code,c("AB_1","AB_2","AB_3","KO_1","KO_2","KO_4")))
   ss<-xml(19,"xl/sharedStrings.xml");sx<-xml(19,"xl/worksheets/sheet1.xml")
   s<-regmatches(ss,gregexpr("<si><t[^>]*>[^<]*</t></si>",ss,perl=TRUE))[[1]]
   s<-sub("^<si><t[^>]*>","",sub("</t></si>$","",s))
   stopifnot(length(s)==35419L,all(s[16:21]==paste0("read_count_",code)))
   rows<-strsplit(sx,"<row ",fixed=TRUE)[[1]][-1]
   stopifnot(length(rows)==17697L)
   recs<-do.call(rbind,lapply(c(gene,"Mme"),function(g){
     ix<-which(s==g)-1L; stopifnot(length(ix)==1)
     p<-paste0('<c r="C[0-9]+" t="s"><v>',ix,'</v>')
     r<-grep(p,rows,perl=TRUE);stopifnot(length(r)==1L)
     cnt<-vapply(paste0(LETTERS[16:21],r),function(cell)val(rows[r],cell),numeric(1))
     data.frame(gene=g,GSM=gsm,library=code,condition=rep(c("WT","CD31-KD"),each=3),
                worksheet_row=r,count=unname(cnt))
   }))
   wr(recs,"GSE331306_count_coverage")
   rm(sx,ss,rows)
 }
 if(avail(c(8,9))){
    y<-mat(8,",");m<-mat(9,",")
    stopifnot(ncol(y)==73,nrow(m)==72,!anyDuplicated(m[[2]]),setequal(names(y)[-1],m[[2]]),all(gene%in%y[[1]]))
    z<-subset(m,Age==6 & Region=="Cx" & Genotype=="5xFAD")
    stopifnot(all(table(z$MeXO4)==7),nrow(z)==14)
    wr(as.data.frame(table(MeXO4=z$MeXO4,sex=z$Sex,run=z$Run)),"GSE165306_6m_cortex")
    wr(data.frame(gene=gene,nonzero_of_14=rowSums(y[match(gene,y[[1]]),z[[2]]]>0)),"GSE165306_gene_coverage")
 }
 if(avail(3)){
    a<-mat(3);stopifnot(nrow(a)==17951,all(gene%in%a$Symbol))
    wr(data.frame(group=c("WT","XO4p","XO4n"),columns=vapply(c("WT","XO4p","XO4n"),function(j)
            sum(grepl(paste0("^",j,"[0-9]+_logRPKM$"),names(a))),integer(1))),"GSE229418_logRPKM_columns")
 }
 if(avail(c(17,18))){
    meta<-mat(18);yy<-mat(17);stopifnot(setequal(names(yy),meta$SampleName))
    mouse<-sub("_.*","",meta$SampleName)
    wr(data.frame(n_GSM=7,profiles=nrow(meta),mouse_codes=length(unique(mouse)),codes_with_two=sum(table(mouse)==2)),
             "GSE290076_unit_check")
 }
 for(j in c(4,11,20))if(avail(j)){
    a<-mat(j)
    wr(data.frame(sample=names(a)[-1],feature_rows=nrow(a)),paste0(sub("_.*","",basename(path(j))),"_libraries"))
 }
 for(j in 21:26)if(avail(j)){
   zz<-txt(j);z<-grep("^!Sample_(geo_accession|title) = ",zz,value=TRUE)
   wr(data.frame(GSM=sub("^.* = ","",grep("geo_accession",z,value=TRUE)),
       title=sub("^!Sample_title = ","",grep("^!Sample_title",z,value=TRUE))),paste0(sub("_.*","",basename(path(j))),"_sample_titles"))
 }
 wr(rec[,c("file","status")],"Audit_completed")
 message(sum(rec$status=="verified"),"/",nrow(rec)," files verified. Outputs: ",out)
 invisible(out)
}
go()
})
