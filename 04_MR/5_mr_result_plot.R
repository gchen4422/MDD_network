library(metafor)


###LDL to CAD####

#ldl_dat = data.frame()

#for (i in 1:5) {
##  ldl_dat = rbind(ldl_dat,dat)
#}

ldl_dat = result


SE = (as.numeric(ldl_dat$BETA)-as.numeric(ldl_dat$BETA_L95))/1.96


ldl_dat = cbind(ldl_dat,SE)


df = ldl_dat

colnames(df) = c("numSNP","estimate","estimate_l95","estimate_u95","p","METHOD","F","exposure","outcome","stderr")

df_sub = df[,c(1,2,3,4,5,7,10)]

df_rest = df[,c(6,8,9)]

df_sub = df_sub %>% mutate_if(is.character,as.numeric)

df = cbind(df_sub,df_rest)
#df = df %>% filter(METHOD %in% c("Weight median","ivw","MR-egger","MR-cML","MR-horse") )

forest(
  exp(df$estimate),
  sei = df$stderr,
  slab = sprintf("    %s", df$METHOD),
  xlab = "Estimated causal effect (OR)",
  annotate = FALSE,
  ilab = data.frame(
    #sprintf("%.2f", exp(df$estimate)),
    #sprintf("(%.2f, %.2f)", exp(df$estimate - z * df$stderr), exp(df$estimate + z * df$stderr)),
    #as.character(df$p)),
    sprintf("%2.2e", df$p),
    as.character(df$numSNP)),
  ilab.xpos = c(1.9,2.2),
  pch = 16,
  psize = 1,
  #atransf = exp,
  at = c(0.5,1,1.8),
  rows = rev(1:7),
  xlim = c(0, 2.5),
  ylim = c(0, 10),
  refline=1,
  cex=1
)

# plot disease labels
par(font=2)
text(0.5, c(15, 29,43 , 57, 71), pos=4, c("Setting 5","Setting 4","Setting 3","Setting 2","Setting 1"))

text(c(1.75,2.05), 7.67, pos=4, c("P-VALUE","NumSNP"))

#dev.off()


###HDL to CAD####

hdl_dat = data.frame()


for (i in 1:5) {
  dat = fread(paste0("hdl_cad_result_",i))
  hdl_dat = rbind(hdl_dat,dat)
}


SE = (hdl_dat$BETA-hdl_dat$BETA_L95)/1.96
ID = c(rep(1,8),rep(2,8),rep(3,8),rep(4,8),rep(5,8))

hdl_dat = cbind(hdl_dat,SE,ID)

hdl_dat$METHOD = rep(c("Weight median","IVW","MR-egger","Weight mode","MR-raps","MR-cML-DP","MR-cML","MR-horse"),5)

df = hdl_dat

colnames(df) = c("numSNP","estimate","estimate_l95","estimate_u95","p","METHOD","F","exposure","outcome","stderr")


df = df %>% filter(METHOD %in% c("Weight median","IVW","MR-egger","MR-cML","MR-horse") )


forest(
  exp(df$estimate),
  sei = df$stderr,
  slab = sprintf("    %s", df$outcome),
  xlab = "Estimated causal effect (OR)",
  annotate = FALSE,
  ilab = data.frame(
    #sprintf("%.2f", exp(df$estimate)),
    #sprintf("(%.2f, %.2f)", exp(df$estimate - z * df$stderr), exp(df$estimate + z * df$stderr)),
    #as.character(df$p)),
    sprintf("%2.2e", df$p),
    as.character(df$numSNP),
    df$heterogeneity,
    df$outcome,
    df$confounder),
  ilab.xpos = c(1.6,1.7,1.8,1.85,1.9),
  pch = 16,
  psize = 1,
  #atransf = exp,
  at = c(0.6,1,1.5),
  rows = rev(c(2*(2:6), 2*(9:13), 2*(16:20), 2*(23:27),2*(30:34))),
  xlim = c(0.3, 2),
  ylim = c(0, 76),
  refline=1,
  cex=1
)

# plot disease labels
par(font=2)
text(0.3, c(15, 29,43 , 57, 71), pos=4, c("Setting 5","Setting 4","Setting 3","Setting 2","Setting 1"))

text(c(1.55,1.65,1.77,1.82,1.87), 71, pos=4, c("P-VALUE","NumSNP","HET","OUT","CON"))

#dev.off()


###TG to CAD####

tc_dat = data.frame()


for (i in 1:5) {
  dat = fread(paste0("tc_cad_result_",i))
  tc_dat = rbind(tc_dat,dat)
}


SE = (tc_dat$BETA-tc_dat$BETA_L95)/1.96
ID = c(rep(1,8),rep(2,8),rep(3,8),rep(4,8),rep(5,8))

tc_dat = cbind(tc_dat,SE,ID)

tc_dat$METHOD = rep(c("Weight median","IVW","MR-egger","Weight mode","MR-raps","MR-cML-DP","MR-cML","MR-horse"),5)

df = tc_dat

colnames(df) = c("numSNP","estimate","estimate_l95","estimate_u95","p","p1","stderr","p2")

df$heterogeneity = c(rep("No",8),rep("Yes",8),rep("No",8),rep("Yes",8),rep("Yes",8))

df$outcome = c(rep("No",8),rep("No",8),rep("Yes",8),rep("Yes",8),rep("Yes",8))

df$confounder = c(rep("No",8),rep("No",8),rep("No",8),rep("No",8),rep("Yes",8))

df = df %>% filter(p1 %in% c("Weight median","IVW","MR-egger","MR-cML","MR-horse") )



forest(
  exp(df$estimate),
  sei = df$stderr,
  slab = sprintf("    %s", df$p1),
  xlab = "Estimated causal effect (OR)",
  annotate = FALSE,
  ilab = data.frame(
    #sprintf("%.2f", exp(df$estimate)),
    #sprintf("(%.2f, %.2f)", exp(df$estimate - z * df$stderr), exp(df$estimate + z * df$stderr)),
    sprintf("%2.2e", df$p),
    as.character(df$numSNP),
    df$heterogeneity,
    df$outcome,
    df$confounder),
  ilab.xpos = c(2.1,2.2,2.3,2.35,2.4),
  pch = 16,
  psize = 1,
  #atransf = exp,
  at = c(0.7,1,2),
  rows = rev(c(2*(2:6), 2*(9:13), 2*(16:20), 2*(23:27),2*(30:34))),
  xlim = c(0.44, 2.45),
  ylim = c(0, 76),
  refline=1,
  cex=1
)

# plot disease labels
par(font=2)
text(0.45, c(15, 29,43 , 57, 71), pos=4, c("Setting 5","Setting 4","Setting 3","Setting 2","Setting 1"))

text(c(2.04,2.14,2.26,2.31,2.36), 71, pos=4, c("P-VALUE","NumSNP","HET","OUT","CON"))

#dev.off()

