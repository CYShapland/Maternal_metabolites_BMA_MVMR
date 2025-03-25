# All analyses relating to UK Biobank dataset. Main analysis, convergence check, vary PP, vary sigma

library(readr);library(data.table);library(TwoSampleMR);library(stringr);library(readxl)
source("BMA_functions/VZ_summary_mvMR_SSS_function_pval.R")
source("BMA_functions/VZ_summary_mvMR_BF_function_pval.R")

# 1. Select multivariate genetic instruments, p-value<5x10^-8, Rsq<0.01
nmr_metabolites_UKBB=read_excel("nmr_metabolites_20210610.xlsx")
ao=available_outcomes()
trait_linkage=ao[grep("met-d", ao$id),]
nmr_metabolites_UKBB=nmr_metabolites_UKBB[which(nmr_metabolites_UKBB$Include=="yes"),]
nmr_metabolites_UKBB$Name=paste0("met-d-", nmr_metabolites_UKBB$Name)
names(nmr_metabolites_UKBB)[which(names(nmr_metabolites_UKBB)=="Name")]="GWAS_id"
# mvmr_instr=mv_extract_exposures(nmr_metabolites_UKBB$GWAS_id, clump_r2=0.01) -- times out, read from main_analysis_ukbb.R script
mvmr_instr=read_csv("mvmr_instruments.csv")[,-1]


# 2. Format exposure data, include effect and other alleles
setDT(mvmr_instr)
#save(mvmr_instr, file="data/exposure_instrument.RData")

# 3. Format outcome data
outcome_dat=read_outcome_data(snps=mvmr_instr$SNP,filename="Maternal_Effect_European_meta_NG2019_2.txt.gz",snp_col="RSID", beta_col = "beta",
                              effect_allele_col = "ea",other_allele_col = "nea" , eaf_col = "eaf", pval_col = "p", phenotype_col = "Birthweight")
#save(outcome_dat, file="data/outcome_instrument.RData")

#  4. Harmonise - new function (CY)
load("data/exposure_instrument.RData")
load("data/outcome_instrument.RData")
mvmr_harm=mv_harmonise_data(mvmr_instr, outcome_dat, harmonise_strictness=2)

#  5. Format for mvmr-bma implementation
bw_beta=mvmr_harm$outcome_beta
bw_se=mvmr_harm$outcome_se
betaX_2=mvmr_harm$exposure_beta
rf_2=colnames(mvmr_harm$exposure_beta)
rs_2=rownames(mvmr_harm$exposure_beta)
betaX_ivw_2=betaX_2/bw_se
bw_beta_ivw_2=bw_beta/bw_se
bw_nmr_input_2=new(Class = "mvMRInput", betaX = as.matrix(betaX_ivw_2), betaY=as.matrix(bw_beta_ivw_2), snps=rs_2, exposure=rf_2, outcome = "Birthweight")


#  6. Run mvmr-bma
load("data/BMA_input_data.RData")
BMA_output=summarymvMR_SSS(bw_nmr_input_2, kmin=1, kmax=12, prior_prob=0.1, max_iter=100000) # takes a while to run
mr.bw_BMA.out.step1=sss.report.mr.bma(BMA_output, top=46, digits=5)
best.model.out.step1=sss.report.best.model(BMA_output, prior_sigma=0.5, top=100, digits=5)


#  7. Rename traits with informative names
rename_traits=as.data.frame(best.model.out.step1)
rename_traits_mr=as.data.frame(mr.bw_BMA.out.step1)
for (j in 1:nrow(ao))
{
  rename_traits$`rf combination`=gsub(ao$id[j], ao$trait[j], rename_traits$`rf combination`)
  rename_traits_mr$rf=gsub(ao$id[j], ao$trait[j], rename_traits_mr$rf)
}
best.model.out.updated=rename_traits
mr.bw_BMA.out.updated=rename_traits_mr
best.model.out.updated=apply(best.model.out.updated, 2, as.character)
mr.bw_BMA.out.updated=apply(mr.bw_BMA.out.updated, 2, as.character)

# run on desktop - empirical p value 

# permute_bma = create.permutations(BMA_output, nrepeat = 100000, save.matrix=TRUE, file.name = "main_analysis_permutation_mrBMA.csv")
# empirical.p = calculate.p(BMA_output, permute_bma)
# empirical.p 


#  8. Save output
write.csv(best.model.out.updated, "main_analysis_best_model.csv")
write.csv(mr.bw_BMA.out.updated, "main_analysis_BMA_out_default.csv")

# 9. Q-statistics, df~= number of SNPs
diag_ppthresh = 0.02
nr_diag = length(which(best.model.out.step1[,2] >= diag_ppthresh))
nr_diag
model_index = names(which(best.model.out.step1[,2] >= diag_ppthresh))
model_index

title = rep("1", nr_diag)
predicted_bw = matrix(ncol=nr_diag, nrow=length(bw_beta_ivw_2))
cD = matrix(ncol=nr_diag, nrow=length(bw_beta_ivw_2))
cD_thresh = vector(length=nr_diag)
Q = matrix(ncol=nr_diag, nrow=length(bw_beta_ivw_2))

for(i in 1:nr_diag){
  print(as.numeric(unlist(strsplit(model_index[i], ","))))
  if(length(as.numeric(unlist(strsplit(model_index[i], ","))))>1){
    betaX_model = cbind(betaX_ivw_2[,as.numeric(unlist(strsplit(model_index[i], ",")))])
  }
  else{
    betaX_model = as.matrix(betaX_ivw_2[,as.numeric(unlist(strsplit(model_index[i], ",")))])
  }	
  title[i] = paste(rf_2[as.numeric(unlist(strsplit(model_index[i], ",")))],collapse=' + ')
  sigma_vec = rep(0.5, ncol(betaX_ivw_2))
  cD[,i] = cooksD(bw_beta_ivw_2,betaX_ivw_2,sigma_vec)$cooksD
  cD_thresh[i] = cooksD(bw_beta_ivw_2,betaX_ivw_2,sigma_vec)$cooksD_thresh
  H_fm = betaX_ivw_2 %*% solve(t(betaX_ivw_2) %*% betaX_ivw_2 + sigma_vec^{-2} ) %*% t(betaX_ivw_2)
  predicted_bw[,i] = H_fm %*% bw_beta_ivw_2
  Q[,i] = (bw_beta_ivw_2-predicted_bw[,i])^2
  
}
rownames(Q)=rs_2

print(c("q chi sq. value:", qchisq(0.05, 610, lower.tail=F)))
p_adjust = 0.05/length(betaX_ivw_2)
q_thresh=qchisq(p_adjust, df=1, ncp = 0, lower.tail = FALSE, log.p = FALSE)
print(c("q threshold:", q_thresh))
# critical value 22.77874

pdf("qplots.pdf")
for(i in 1:nr_diag){
  
  df = data.frame(x=predicted_bw[,i], y =bw_beta_ivw_2, Q = Q[,i], SNPs = rs_2)
  q_plot=(ggplot(df, aes(x, y)) +  geom_point(aes(colour = Q), size =4) + scale_colour_gradientn(colours = c("white", "yellow", "green", "darkgreen"), values=c(0,0.027,0.1,0.5,1))
          + labs(x = "predicted beta bw", y="observed beta bw", colour="Q") + geom_hline(yintercept = 0, linetype="dotted") + 
            geom_vline(xintercept = 0, linetype="dotted") +  geom_text(aes(label=ifelse(Q>q_thresh,as.character(SNPs),'')),hjust=0.5, vjust=-1, size=5) + 
            theme(axis.text.x = element_text(size = 13), axis.text.y = element_text(size = 13), axis.title.x = element_text(size = 18), 
                  axis.title.y = element_text(size = 18), legend.text=element_text(size=16),legend.title=element_text(size=18)) + ggtitle(title[i]))
  print(q_plot)
}
dev.off()

maxQ=apply(Q, MARGIN=1, FUN=max)
sort.ix = sort.int(maxQ, decreasing=TRUE, index.return=TRUE)
Q_tab=cbind(round(Q,digits=3), round(maxQ,digits=3))
Q_tab=Q_tab[sort.ix$ix,][1:30,]
Q_tab=as.data.frame(Q_tab[,1])
Q_tab$SNP=rownames(Q_tab)
colnames(Q_tab)=c("Q value", "SNP")
write.csv(Q_tab, "qvalues.csv")


# 10. Cooks D
pdf("Cooksdplots.pdf")
for(i in 1:nr_diag){
  
  df = data.frame(x=predicted_bw[,i], y =bw_beta_ivw_2, cD = cD[,i], SNPs = rs_2)
  print(ggplot(df, aes(x, y)) +  geom_point(aes(colour = cD), size =4) + 
          scale_colour_gradientn(colours = c("white", "orange", "red", "darkred"), values=c(0,0.027,0.1,0.5,1))  + 
          labs(x = "predicted beta bw", y="observed beta bw", colour="Cooks D") + geom_hline(yintercept = 0, linetype="dotted") + 
          geom_vline(xintercept = 0, linetype="dotted") +  geom_text(aes(label=ifelse(cD>cD_thresh[i],as.character(SNPs),'')),hjust=0.5, vjust=-1, size=5) + 
          theme(axis.text.x = element_text(size = 13), axis.text.y = element_text(size = 13), axis.title.x = element_text(size = 18), axis.title.y = element_text(size = 18), legend.text=element_text(size=16),legend.title=element_text(size=18)) + 
          ggtitle(title[i]))
  
}
dev.off()

cD_thresh
for(i in 1:nr_diag){
  print(rs_2[which(cD[,i] > cD_thresh[i])])
}

rownames(cD)=rownames(betaX_ivw_2)
maxCD=apply(cD, MARGIN=1, FUN=max)
sort.ix = sort.int(maxCD, decreasing=TRUE, index.return=TRUE)
cooksD_tab=cbind(round(cD,digits=3), round(maxCD,digits=3))
cooksD_tab=cooksD_tab[sort.ix$ix,][1:30,]
cooksD_tab=as.data.frame(cooksD_tab[,1])
cooksD_tab$SNP=rownames(cooksD_tab)
colnames(cooksD_tab)=c("max cooksD", "SNP")
write.csv(cooksD_tab, "Cooksdvalues.csv")


#  11. Run mvmr-bma for convergence
BMA_output=summarymvMR_SSS(bw_nmr_input_2, kmin=1, kmax=12, prior_prob=0.1, max_iter=500000) # takes a while to run
mr.bw_BMA.out.step1=sss.report.mr.bma(BMA_output, top=46, digits=5)
best.model.out.step1=sss.report.best.model(BMA_output, prior_sigma=0.5, top=100, digits=5)


#  12. Rename traits with informative names
rename_traits=as.data.frame(best.model.out.step1)
rename_traits_mr=as.data.frame(mr.bw_BMA.out.step1)
for (j in 1:nrow(ao))
{
  rename_traits$`rf combination`=gsub(ao$id[j], ao$trait[j], rename_traits$`rf combination`)
  rename_traits_mr$rf=gsub(ao$id[j], ao$trait[j], rename_traits_mr$rf)
}
best.model.out.updated=rename_traits
mr.bw_BMA.out.updated=rename_traits_mr
best.model.out.updated=apply(best.model.out.updated, 2, as.character)
mr.bw_BMA.out.updated=apply(mr.bw_BMA.out.updated, 2, as.character)

#  13. Save output
write.csv(best.model.out.updated, "convergence_best_model.csv")
write.csv(mr.bw_BMA.out.updated, "convergence_BMA_out_default.csv")


# 14. Number of snps per exposure
no_snps=as.data.frame(matrix(0,ncol=2, nrow=length(unlist(mvmr_harm$expname[,1]))))
colnames(no_snps)=c("Metabolite", "N SNPs")
for (i in 1:length(unlist(mvmr_harm$expname[,1])))
{
  uvmr_instruments=extract_instruments(unlist(mvmr_harm$expname[i,1]),p1=5e-8,clump=T,r2=0.01)
  no_snps[i,]=c(strsplit(unlist(mvmr_harm$expname[i,2]), " |", fixed=T)[[1]][1],length(which(uvmr_instruments$SNP%in%rs_2)))
  print(i)
}
write.csv(no_snps, "ukbb_no_snps.csv")


# 15. Vary posterior probability. Default sigma and number of iterations.
prior_prob=c(0.01, 0.05, 0.10, 0.20)
mr.bw_BMA.out.step1=vector("list",length(prior_prob))
best.model.out.step1=vector("list",length(prior_prob))
for (i in 1:length(prior_prob))
{
  print("start")
  BMA_output=summarymvMR_SSS(bw_nmr_input_2, kmin=1, kmax=12, prior_prob=prior_prob[i], max_iter=100000)
  mr.bw_BMA.out.step1[[i]]=sss.report.mr.bma(BMA_output, top=10)
  best.model.out.step1[[i]]=sss.report.best.model(BMA_output, prior_sigma=0.5, top=10)
  print(i)
}


# 16. Rename traits with informative names
for (i in 1:length(best.model.out.step1))
{
  rename_traits=as.data.frame(best.model.out.step1[[i]])
  rename_traits_mr=as.data.frame(mr.bw_BMA.out.step1[[i]])
  for (j in 1:nrow(ao))
  {
    rename_traits$`rf combination`=gsub(ao$id[j], ao$trait[j], rename_traits$`rf combination`)
    rename_traits_mr$rf=gsub(ao$id[j],ao$trait[j], rename_traits_mr$rf)
  }
  assign(paste0("best_model_out_step1",i),rename_traits)
  assign(paste0("mr_bw_BMA.out_step1",i),rename_traits_mr)
}
best.model.out.step1.updated=do.call("list",mget(grep("best_model_out_step1",names(.GlobalEnv),value=TRUE)))
mr.bw_BMA.out.step1.updated=do.call("list",mget(grep("mr_bw_BMA.out_step1",names(.GlobalEnv),value=TRUE)))


# 17. Save output
superset=do.call(cbind, Map(cbind, best.model.out.step1.updated))
df=data.frame(matrix(unlist(superset),nrow=10))
RF=seq(1,10,by=3)
PP=seq(2,11,by=3)
CE=seq(3,12,by=3)
colnames(df)[RF]=paste0("RF_model",1:4,"")
colnames(df)[PP]=paste0("Posteriorprob_model",1:4)
colnames(df)[CE]=paste0("Causalestimate_model",1:4)
write.csv(df,"main_analysis_best_model_vary_pp.csv")

superset=do.call(cbind, Map(cbind, mr.bw_BMA.out.step1.updated))
df=data.frame(matrix(unlist(superset),nrow=10))
RF=seq(1,10,by=3)
MI=seq(2,11,by=3)
AE=seq(3,12,by=3)
colnames(df)[RF]=paste0("RF_model",1:4,"")
colnames(df)[MI]=paste0("MarginalInclusion_model",1:4)
colnames(df)[AE]=paste0("Averageeffect_model",1:4)
write.csv(df, "main_analysis_BMA_out_vary_pp.csv")


# 18. Vary sigma. Hold posterior probability and number of iterations at default.
sigma=c(0.1, 0.3, 0.5, 0.7)
mr.bw_BMA.out.step3=vector("list",length(sigma))
best.model.out.step3=vector("list",length(sigma))
for (i in 1:length(sigma))
{
  BMA_output=summarymvMR_SSS(bw_nmr_input_2, kmin=1, kmax=12, prior_prob=0.1, sigma=sigma[i], max_iter=100000)
  mr.bw_BMA.out.step3[[i]]=sss.report.mr.bma(BMA_output, top=10)
  best.model.out.step3[[i]]=sss.report.best.model(BMA_output, prior_sigma=sigma[i], top=10)
  print(i)
}


# 19. Rename traits.
for (i in 1:length(best.model.out.step3))
{
  rename_traits=as.data.frame(best.model.out.step3[[i]])
  rename_traits_mr=as.data.frame(mr.bw_BMA.out.step3[[i]])
  for (j in 1:nrow(ao))
  {
    rename_traits$`rf combination`=gsub(ao$id[j], ao$trait[j], rename_traits$`rf combination`)
    rename_traits_mr$rf=gsub(ao$id[j], ao$trait[j], rename_traits_mr$rf)
  }
  assign(paste0("best_model_out_step3",i),rename_traits)
  assign(paste0("mr_bw_BMA.out_step3",i),rename_traits_mr)
}
best.model.out.step3.updated=do.call("list",mget(grep("best_model_out_step3",names(.GlobalEnv),value=TRUE)))
mr.bw_BMA.out.step3.updated=do.call("list",mget(grep("mr_bw_BMA.out_step3",names(.GlobalEnv),value=TRUE)))


# 20. Save output
superset=do.call(cbind, Map(cbind, best.model.out.step3.updated))
df=data.frame(matrix(unlist(superset),nrow=10))
RF=seq(1,12,by=3)
MI=seq(2,13,by=3)
AE=seq(3,14,by=3)
colnames(df)[RF]=paste0("RF_model",1:4,"")
colnames(df)[MI]=paste0("MarginalInclusion_model", 1:4)
colnames(df)[AE]=paste0("Averageeffect_model", 1:4)
write.csv(df,"main_analysis_best_model_vary_sigma.csv")

superset=do.call(cbind, Map(cbind, mr.bw_BMA.out.step3.updated))
df=data.frame(matrix(unlist(superset),nrow=10))
RF=seq(1,12,by=3)
MI=seq(2,13,by=3)
AE=seq(3,14,by=3)
colnames(df)[RF]=paste0("RF_model",1:4,"")
colnames(df)[MI]=paste0("MarginalInclusion_model", 1:4)
colnames(df)[AE]=paste0("Averageeffect_model", 1:4)
write.csv(df,"main_analysis_BMA_out_vary_sigma.csv")


# 21. Rerun main without influential SNPs and outliers

# remove 	rs7137828, rs2168101, rs1801133 (outliers) and none for influential

mvmr_wo_infl_out=read_csv("mvmr_instruments.csv")[,-1]
outliers=c(	"rs7137828", "rs2168101", "rs1801133")
infl=c(NA)
mvmr_wo_infl_out=mvmr_wo_infl_out[-which(mvmr_wo_infl_out$SNP%in%c(infl, outliers)),]

setDT(mvmr_wo_infl_out)

outcome_dat=read_outcome_data(snps=mvmr_wo_infl_out$SNP,filename="Maternal_Effect_European_meta_NG2019_2.txt.gz",snp_col="RSID", beta_col = "beta",
                              effect_allele_col = "ea",other_allele_col = "nea" , eaf_col = "eaf", pval_col = "p", phenotype_col = "Birthweight")

mvmr_harm_wo_infl_out=mv_harmonise_data(mvmr_wo_infl_out, outcome_dat, harmonise_strictness=2)

bw_beta=mvmr_harm_wo_infl_out$outcome_beta
bw_se=mvmr_harm_wo_infl_out$outcome_se
betaX_2=mvmr_harm_wo_infl_out$exposure_beta
rf_2=colnames(mvmr_harm_wo_infl_out$exposure_beta)
rs_2=rownames(mvmr_harm_wo_infl_out$exposure_beta)
betaX_ivw_2=betaX_2/bw_se
bw_beta_ivw_2=bw_beta/bw_se
bw_nmr_input_2=new(Class = "mvMRInput", betaX = as.matrix(betaX_ivw_2), betaY=as.matrix(bw_beta_ivw_2), snps=rs_2, exposure=rf_2, outcome = "Birthweight")

BMA_output=summarymvMR_SSS(bw_nmr_input_2, kmin=1, kmax=12, prior_prob=0.1, max_iter=100000) # takes a while to run
mr.bw_BMA.out.step1=sss.report.mr.bma(BMA_output, top=46, digits=5)
best.model.out.step1=sss.report.best.model(BMA_output, prior_sigma=0.5, top=100, digits=5)

rename_traits=as.data.frame(best.model.out.step1)
rename_traits_mr=as.data.frame(mr.bw_BMA.out.step1)
for (j in 1:nrow(ao))
{
  rename_traits$`rf combination`=gsub(ao$id[j], ao$trait[j], rename_traits$`rf combination`)
  rename_traits_mr$rf=gsub(ao$id[j], ao$trait[j], rename_traits_mr$rf)
}
best.model.out.updated=rename_traits
mr.bw_BMA.out.updated=rename_traits_mr
best.model.out.updated=apply(best.model.out.updated, 2, as.character)
mr.bw_BMA.out.updated=apply(mr.bw_BMA.out.updated, 2, as.character)

write.csv(best.model.out.updated, "main_analysis_best_model_wo_infl_out.csv")
write.csv(mr.bw_BMA.out.updated, "main_analysis_BMA_out_default_wo_infl_out.csv")

