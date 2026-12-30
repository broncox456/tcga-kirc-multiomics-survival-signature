args<-commandArgs(trailingOnly=TRUE);if(length(args)!=3)stop("Rscript revision/survival_audit.R clinical.tsv clusters.tsv rppa.tsv")
suppressPackageStartupMessages({library(survival);library(cluster)})
dir.create("results/revision",recursive=TRUE,showWarnings=FALSE)
c<-read.delim(args[1],check.names=FALSE);cl<-read.delim(args[2],check.names=FALSE)
stopifnot(!anyDuplicated(c$patient_id),!anyDuplicated(cl$patient_id))
m<-merge(cl,c,by="patient_id",all.x=TRUE,sort=FALSE);stopifnot(nrow(m)==475,all(m$OS %in% c(0,1)),all(m$OS.time>0))
m$time<-as.numeric(m$OS.time);m$event<-as.integer(m$OS);m$age10<-as.numeric(m$age_at_initial_pathologic_diagnosis)/10
m$sex<-factor(m$gender,levels=c("FEMALE","MALE"))
# Original script read clinical_stage; every matched KIRC record has Not Applicable.
# Correct staging variable: pathologic AJCC stage.
m$stage<-factor(ifelse(m$ajcc_pathologic_tumor_stage %in% paste("Stage",c("I","II","III","IV")),m$ajcc_pathologic_tumor_stage,NA),
 levels=paste("Stage",c("I","II","III","IV")))
m$grade<-factor(ifelse(m$histological_grade %in% c("G1","G2"),"G1-G2",ifelse(m$histological_grade %in% c("G3","G4"),"G3-G4",NA)),levels=c("G1-G2","G3-G4"))
m$cluster<-factor(m$cluster,levels=c(2,1),labels=c("large","small"))
ok<-complete.cases(m[,c("time","event","age10","sex","stage","grade","cluster")]);d<-m[ok,]
cat("Complete",nrow(d),"events",sum(d$event),"\n")
# Compare crude and adjusted on the same records; full-cohort descriptive crude is separate.
f0<-coxph(Surv(time,event)~cluster,data=d,x=TRUE)
f1<-coxph(Surv(time,event)~age10+sex+stage+grade,data=d,x=TRUE)
f2<-coxph(Surv(time,event)~age10+sex+stage+grade+cluster,data=d,x=TRUE)
f3<-coxph(Surv(time,event)~age10+sex+cluster+strata(stage)+strata(grade),data=d,x=TRUE)
full<-coxph(Surv(time,event)~cluster,data=m,x=TRUE)
asrow<-function(f,label){
 cc<-summary(f)$coefficients;ci<-summary(f)$conf.int
 j<-which(rownames(cc)=="clustersmall"); data.frame(model=label,n=f$n,events=f$nevent,HR=ci[j,"exp(coef)"],CI_lower=ci[j,"lower .95"],CI_upper=ci[j,"upper .95"],p=cc[j,"Pr(>|z|)"])
}
out<-rbind(asrow(full,"crude_all"),asrow(f0,"crude_complete"),asrow(f2,"adjusted_age_sex_AJCC_grade"),asrow(f3,"stage_grade_stratified"))
write.table(out,"results/revision/cluster_hazard_ratios.tsv",sep="\t",quote=FALSE,row.names=FALSE)
phs<-cox.zph(f3);write.table(data.frame(term=rownames(phs$table),phs$table,row.names=NULL),"results/revision/stratified_ph.tsv",sep="\t",quote=FALSE,row.names=FALSE);ph<-cox.zph(f2);write.table(data.frame(term=rownames(ph$table),ph$table,row.names=NULL),"results/revision/proportional_hazards.tsv",sep="\t",quote=FALSE,row.names=FALSE)
lrt<-anova(f1,f2,test="LRT");print(lrt)
summary<-data.frame(total=nrow(m),complete=nrow(d),excluded=nrow(m)-nrow(d),events=sum(d$event),stage_missing=sum(is.na(m$stage)),grade_missing=sum(is.na(m$grade)),old_stage_not_applicable=sum(m$clinical_stage=="[Not Applicable]"),clinical_C=summary(f1)$concordance[1],clinical_cluster_C=summary(f2)$concordance[1],delta_C=summary(f2)$concordance[1]-summary(f1)$concordance[1],LR_p=lrt[2,"Pr(>|Chi|)"],ph_global=ph$table["GLOBAL","p"],ph_cluster=ph$table["cluster","p"])
write.table(summary,"results/revision/summary.tsv",sep="\t",quote=FALSE,row.names=FALSE)
print(out);print(summary);print(ph)
# Cluster stability on outcome-blind protein features.
r<-read.delim(args[3],check.names=FALSE);r$patient_id<-substr(r$SampleID,1,12)
cols<-setdiff(colnames(r),c("SampleID","TumorType","patient_id"))
a<-aggregate(lapply(r[,cols,drop=FALSE],as.numeric),list(patient_id=r$patient_id),function(z)mean(z,na.rm=TRUE))
ids<-a$patient_id;a<-as.matrix(a[,-1]);rownames(a)<-ids;a<-a[m$patient_id,,drop=FALSE]
stopifnot(nrow(a)==nrow(m));a<-a[,colSums(is.finite(a))>0,drop=FALSE]
for(j in seq_len(ncol(a)))a[!is.finite(a[,j]),j]<-median(a[is.finite(a[,j]),j])
a<-a[,apply(a,2,var)>0,drop=FALSE]
ari<-function(x,y){t<-table(x,y);ch<-function(z)sum(z*(z-1)/2);n<-sum(t);A<-ch(rowSums(t));B<-ch(colSums(t));E<-A*B/(n*(n-1)/2);(ch(t)-E)/((A+B)/2-E)}
pc<-prcomp(a,scale.=TRUE)$x
set.seed(123);orig<-kmeans(pc[,1:2],2,nstart=50)$cluster
sens<-data.frame(PCs=c(2,5,10),ARI=NA_real_,silhouette=NA_real_,sizes="")
for(i in seq_len(nrow(sens))){q<-pc[,1:sens$PCs[i],drop=FALSE];res<-kmeans(q,2,nstart=50);sens$ARI[i]<-ari(m$cluster,res$cluster);sens$silhouette[i]<-mean(silhouette(res$cluster,dist(q))[,3]);sens$sizes[i]<-paste(sort(table(res$cluster)),collapse="/")}
set.seed(20261230);v<-rep(NA_real_,100)
for(i in seq_along(v)){idx<-sort(sample(nrow(a),floor(.8*nrow(a))));p<-prcomp(a[idx,,drop=FALSE],scale.=TRUE)$x[,1:2];res<-kmeans(p,2,nstart=20);v[i]<-ari(m$cluster[idx],res$cluster)}
sens2<-data.frame(median_ARI=median(v),q05=quantile(v,.05),q95=quantile(v,.95))
write.table(sens,"results/revision/cluster_pc_sensitivity.tsv",sep="\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(iteration=seq_along(v),ARI=v),"results/revision/cluster_resampling.tsv",sep="\t",quote=FALSE,row.names=FALSE)
write.table(sens2,"results/revision/cluster_stability_summary.tsv",sep="\t",quote=FALSE,row.names=FALSE)
print(sens);print(sens2)
# Covariate-adjusted hazard ratio plot; no patient rows exported.
png("results/revision/survival_forest.png",width=1400,height=800,res=150);par(mar=c(4,13,4,2));plot(out$HR,seq_len(nrow(out)),xlim=range(c(out$CI_lower,out$CI_upper,1)),ylim=c(.5,nrow(out)+.5),log="x",pch=19,yaxt="n",xlab="Hazard ratio (small vs large protein cluster)",ylab="",main="TCGA-KIRC | survival association");axis(2,at=seq_len(nrow(out)),labels=c("Crude, all 475","Crude, complete","Adjusted age/sex/stage/grade","Stage/grade stratified"),las=1,cex.axis=.9);segments(out$CI_lower,seq_len(nrow(out)),out$CI_upper,seq_len(nrow(out)));abline(v=1,lty=2,col="gray50");dev.off()
writeLines(capture.output(sessionInfo()),"results/revision/session_info.txt")
