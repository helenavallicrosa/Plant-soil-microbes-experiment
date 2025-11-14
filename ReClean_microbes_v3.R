library(ggplot2)
library(lme4)
library(lmerTest)
library(openxlsx)
library(MuMIn)
library(multcompView)
library(ggpubr)
library(sjPlot)
library(rstatix)

db <- read.xlsx("~/Desktop/WSL/Experiment/FinalExperiment/ReClean_calc.xlsx")
db$Treatment <- factor(db$Treatment, levels = c("C", "D", "W", "WD"))
db$Soil<- factor(db$Soil, levels = c("Int", "Ext"))
db$AG_CN <- db$AG_C/db$AG_N
db$BG_CN <- db$BG_C/db$BG_N

atomN_baseline <- (100*2.031*((0.8041/1000)+1))/
  (1+2.031*((0.8041/1000)+1))

db$atomN_AG <- (100*db$`AG_δ15NAir.(‰)`*((db$`AG_15N.(at-%)`/1000)+1))/
  (1+db$`AG_δ15NAir.(‰)`*((db$`AG_15N.(at-%)`/1000)+1))

db$Nup_AG <- (db$atomN_AG-atomN_baseline)/100*db$AG_biomass_dry*(db$AG_N/100)

db$atomN_BG <- (100*db$`BG_δ15NAir.(‰)`*((db$`BG_15N.(at-%)`/1000)+1))/
  (1+db$`BG_δ15NAir.(‰)`*((db$`BG_15N.(at-%)`/1000)+1))

db$Nup_BG <- (db$atomN_BG-atomN_baseline)/100*db$BG_biomass_dry*(db$BG_N/100)

db$plant_n_stocks <- db$AG_N_stocks+db$BG_N_stocks

hist(db$soil_nitrate_stocks)
db$nitrate_percentage <- (db$soil_nitrate_stocks/db$soil_n_stocks)*100
hist(db$nitrate_percentage)

for (i in 1:nrow(db)){
  if (isTRUE(db$micro_n_stocks[i] < 0) ){
    db$micro_n_stocks[i] <- NA
  }
}

db$propo <- db$micro_n_stocks/db$plant_n_stocks

grass <- subset(db, db$Group == "Grass")
grass$Treatment<- factor(grass$Treatment, levels = c("C", "D", "W", "WD"))
forb <- subset(db, db$Group == "Forb")
forb$Treatment<- factor(forb$Treatment, levels = c("C", "D", "W", "WD"))
nfix <- subset(db, db$Group == "Nfix")
nfix$Treatment<- factor(nfix$Treatment, levels = c("C", "D", "W", "WD"))

graphs_multi <- function(data, variable, letter_y_pos, effect, title, lab_x, xvoid=F, yvoid=F){
  anova <- aov(variable ~ effect*Soil, data = data)
  tukey <- TukeyHSD(anova)
  cld <- multcompLetters4(anova, tukey)
  letters <- cld[["effect:Soil"]][["Letters"]]
  target <- c("C:Int", "C:Ext", "D:Int", "D:Ext", "W:Int", "W:Ext","WD:Int", "WD:Ext")
  letters <- letters[match(target, names(letters))]
  plot <- ggplot(data=data, aes(x=effect, y=variable, fill=Soil))+
    geom_boxplot(outliers = T)+
    theme_bw()+
    # scale_fill_brewer(palette = "Set1")+ #BrBG, PiYG, PRGn, PuOr, RdBu, RdGy, RdYlBu, RdYlGn, Spectral
    ggtitle(title)+
    {if (xvoid) 
      theme(axis.title.x=element_blank(),
          axis.text.x=element_blank())}+
    {if (yvoid) 
      theme(axis.title.y=element_blank(),
            axis.text.y=element_blank())}+
    # ylim(c(-3.1,3.7))+
    xlab("Treatment")+
    annotate("text", x = 0.8, y = letter_y_pos, label = letters[1], fontface = "bold")+ #C:Int
    annotate("text", x = 1.2, y = letter_y_pos, label = letters[2], fontface = "bold")+ #C:Ext
    annotate("text", x = 1.8, y = letter_y_pos, label = letters[3], fontface = "bold")+ #W:Int
    annotate("text", x = 2.2, y = letter_y_pos, label = letters[4], fontface = "bold")+ #W:Ext
    annotate("text", x = 2.8, y = letter_y_pos, label = letters[5], fontface = "bold")+ #C:Int
    annotate("text", x = 3.2, y = letter_y_pos, label = letters[6], fontface = "bold")+ #C:Ext
    annotate("text", x = 3.8, y = letter_y_pos, label = letters[7], fontface = "bold")+ #W:Int
    annotate("text", x = 4.2, y = letter_y_pos, label = letters[8], fontface = "bold")+ #W:Ext
    ylab(lab_x)
  return(plot)
}
general_biomass <- graphs_multi(data=db, variable=db$total_biomass_dry, effect=db$Treatment,
                                letter_y_pos = 17, title = "Biomass production", lab_x="Dry biomass (g)")
general_biomass
intensive <- subset(db, db$Soil == "Int")
extensive <- subset(db, db$Soil == "Ext")
heat <- subset(db, db$Treatment == "W")
drought <- subset(db, db$Treatment == "D")

identify_outliers(as.data.frame(db[,15]))

m1 <- lm(total_biomass_dry ~ Soil, data=heat)
summary(m1)
m1 <- lm(total_biomass_dry ~ Soil, data=drought)
summary(m1)

m2 <- lm(total_biomass_dry ~ Treatment, data=extensive)
summary(m2)

#### Pre-treatment ####
pre_db <- read.xlsx("/Users/vallicro/Desktop/WSL/Experiment/First cut (20-06-24).xlsx")

m1 <- lmer(AG_biomass_dry ~ Warming*Soil + (1|Species), data=pre_db)
summary(m1)

s1 <- summary(m1)

s <- as.data.frame(s1$coefficients)
write.xlsx(s,file= "~/Desktop/WSL/Experiment/Paper/Figures/SM/Pre-treatment_table.xlsx", rowNames=T)

#### Drought category ####

m1 <- lmer(total_biomass_dry ~ Treatment*dt + Treatment*Soil + (1|Species), data=db)
s1 <- summary(m1)
s <- as.data.frame(s1$coefficients)
write.xlsx(s,file= "~/Desktop/WSL/Experiment/Paper/Figures/SM/Include_in_st2a.xlsx", rowNames=T)


m1 <- lmer(micro_c_stocks ~ Treatment*dt + Treatment*Soil + (1|Species), data=db)
summary(m1)
s1 <- summary(m1)
s <- as.data.frame(s1$coefficients)
write.xlsx(s,file= "~/Desktop/WSL/Experiment/Paper/Figures/SM/Include_in_st2b.xlsx", rowNames=T)

#### 1. Biomass production ####
int_n_stocks <- graphs_multi(data=intensive, variable=intensive$total_biomass_dry, effect=intensive$Treatment,
                               letter_y_pos = 16, title = "Biomass production: grasses", lab_x="Dry biomass (g)")
ext_n_stocks <- graphs_multi(data=forb, variable=forb$total_biomass_dry, effect=forb$Treatment,
                              letter_y_pos = 16, title = "Biomass production: forbs", lab_x="Dry biomass (g)")

general_biomass <- graphs_multi(data=db, variable=db$total_biomass_dry, effect=db$Treatment,
                               letter_y_pos = 17, title = "Biomass production", lab_x="Dry biomass (g)")
general_partitioning <- graphs_multi(data=db, variable=db$biomass_partitioning, effect=db$Treatment,
                                letter_y_pos = 8, title = "Biomass partitioning", lab_x="AGB:BGB")


general_n_stocks <- graphs_multi(data=db, variable=db$plant_n_stocks, effect=db$Treatment,
                                 letter_y_pos = 270, title = "Plant N stocks", lab_x="Dry biomass (g)")


grass_n_stocks <- graphs_multi(data=grass, variable=grass$total_biomass_dry, effect=grass$Treatment,
                               letter_y_pos = 16, title = "Biomass production: grasses", lab_x="Dry biomass (g)")
forb_n_stocks <- graphs_multi(data=forb, variable=forb$total_biomass_dry, effect=forb$Treatment,
                              letter_y_pos = 16, title = "Biomass production: forbs", lab_x="Dry biomass (g)")
nfix_n_stocks <- graphs_multi(data=nfix, variable=nfix$total_biomass_dry, effect=nfix$Treatment,
                              letter_y_pos = 16, title = "Biomass production: N fixers", lab_x="Dry biomass (g)")


m_i <- lm(total_biomass_dry ~ Treatment*Group, data=intensive)
m_e <- lm(total_biomass_dry ~ Treatment*Group, data=extensive)
summary(m_i)
summary(m_e)

ggplot(data=intensive, aes(x=Treatment, y=total_biomass_dry, fill=Soil))+
  geom_boxplot(outliers = T)+
  theme_bw()

 
ggplot(data=extensive, aes(x=Treatment, y=total_biomass_dry, fill=Soil))+
  geom_boxplot(outliers = T)+
  theme_bw()

tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/Biomass_production.tif", width=600, height = 500, res= 120)
general_n_stocks
dev.off()

tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/Biomass_partitioning.tif", width=600, height = 500, res= 120)
general_partitioning
dev.off()

tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/Biomass_production(group).tif", width=1600, height = 500, res= 140)
ggarrange(grass_n_stocks, forb_n_stocks, nfix_n_stocks, ncol=3, nrow=1, common.legend =T, legend = "right")
dev.off()

m1 <- lm(total_biomass_dry ~ Soil, data=db)
summary(m1)

#### 2. C N ratios ####

grass_ag <- graphs_multi(data=grass, variable=grass$AG_N, effect=grass$Treatment, #1.4 and 5
                         letter_y_pos = 4.5, title = "Aboveground N: grasses", lab_x="Foliar N (% dw)")
forb_ag <- graphs_multi(data=forb, variable=forb$AG_N, effect=forb$Treatment,
                        letter_y_pos = 4.5, title = "Aboveground N: forbs", lab_x="Foliar N (% dw)")
nfix_ag <- graphs_multi(data=nfix, variable=nfix$AG_N, effect=nfix$Treatment,
                        letter_y_pos = 4.5, title = "Aboveground N: N fixers", lab_x="Foliar N (% dw)")


grass_bg <- graphs_multi(data=grass, variable=grass$BG_N, effect=grass$Treatment,
                         letter_y_pos = 1.6, title = "Belowground N: grasses", lab_x="Root N (% dw)")
forb_bg <- graphs_multi(data=forb, variable=forb$BG_N, effect=forb$Treatment,
                        letter_y_pos = 1.6, title = "Belowground N: forbs", lab_x="Root N (% dw)")
nfix_bg <- graphs_multi(data=nfix, variable=nfix$BG_N, effect=nfix$Treatment,
                        letter_y_pos = 1.6, title = "Belowground N: N fixers", lab_x="Root N (% dw)")

tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/N_conc_group.tif", width=1600, height = 900, res= 140)
ggarrange(grass_ag, forb_ag, nfix_ag, grass_bg, forb_bg, nfix_bg, ncol=3, nrow=2, common.legend =T, legend = "right")
dev.off()

#### 3. Plant N stocks ####

grass_n_stocks <- graphs_multi(data=grass, variable=grass$plant_n_stocks, effect=grass$Treatment,
                               letter_y_pos = 310, title = "Plant N stocks: grasses", lab_x="Plant N stocks (mg N/pot)")
forb_n_stocks <- graphs_multi(data=forb, variable=forb$plant_n_stocks, effect=forb$Treatment,
                              letter_y_pos = 310, title = "Plant N stocks: forbs", lab_x="Plant N stocks (mg N/pot)")
nfix_n_stocks <- graphs_multi(data=nfix, variable=nfix$plant_n_stocks, effect=nfix$Treatment,
                              letter_y_pos = 310, title = "Plant N stocks: N fixers", lab_x="Plant N stocks (mg N/pot)")


tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/plant_N_stocks.tif", width=1600, height = 500, res= 140)
ggarrange(grass_n_stocks, forb_n_stocks, nfix_n_stocks, ncol=3, nrow=1, common.legend =T, legend = "right")
dev.off()

#### 4. Plant N uptake ####

grass_ag_nup <- graphs_multi(data=grass, variable=grass$Nup_AG, effect=grass$Treatment, #0.1
                             letter_y_pos = 0.1, title = "Aboveground Nup: grass", lab_x="Nup")
forb_ag_nup <- graphs_multi(data=forb, variable=forb$Nup_AG, effect=forb$Treatment,
                            letter_y_pos = 0.1, title = "Aboveground Nup: forb", lab_x="Nup")
nfix_ag_nup <- graphs_multi(data=nfix, variable=nfix$Nup_AG, effect=nfix$Treatment,
                            letter_y_pos = 0.1, title = "Aboveground Nup: N fixers", lab_x="Nup")

grass_bg_nup <- graphs_multi(data=grass, variable=grass$Nup_BG, effect=grass$Treatment, #0.023
                             letter_y_pos = 0.022, title = "Belowground Nup: grass", lab_x="Nup")
forb_bg_nup <- graphs_multi(data=forb, variable=forb$Nup_BG, effect=forb$Treatment,
                            letter_y_pos = 0.022, title = "Belowground Nup: forb", lab_x="Nup")
nfix_bg_nup <- graphs_multi(data=nfix, variable=nfix$Nup_BG, effect=nfix$Treatment,
                            letter_y_pos = 0.022, title = "Belowground Nup: N fixers", lab_x="Nup")

tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/Nup.tif", width=1600, height = 900, res= 120)
ggarrange(grass_ag_nup, forb_ag_nup, nfix_ag_nup, grass_bg_nup, forb_bg_nup, nfix_bg_nup, ncol=3, nrow=2, common.legend =T, legend = "right")
dev.off()

#### 5. Microbes ####

grass_micro_stocks <- graphs_multi(data=grass, variable=grass$micro_n_stocks, effect=grass$Treatment,
                                   letter_y_pos = 200, title = "Microbes N stocks: grasses", lab_x="Microbes N stocks (mg N/pot)")
forb_micro_stocks <- graphs_multi(data=forb, variable=forb$micro_n_stocks, effect=forb$Treatment,
                                  letter_y_pos = 200, title = "Microbes N stocks: forbs", lab_x="Microbes N stocks (mg N/pot)")
nfix_micro_stocks <- graphs_multi(data=nfix, variable=nfix$micro_n_stocks, effect=nfix$Treatment,
                                  letter_y_pos = 200, title = "Microbes N stocks: N fixers", lab_x="Microbes N stocks (mg N/pot)")

general_micro_n_stocks <- graphs_multi(data=db, variable=db$micro_n_stocks, effect=db$Treatment,
                                  letter_y_pos = 210, title = "Microbes N stocks", lab_x="Microbes N stocks (mg N/pot)")

general_micro_stocks <- graphs_multi(data=db, variable=db$micro_c_stocks , effect=db$Treatment,
                                     letter_y_pos = 1100, title = "Microbes biomass", lab_x="Microbes C stocks (mg C/pot)")

general_micro_cn_stocks <- graphs_multi(data=db, variable=db$micro_cn, effect=db$Treatment,
                                     letter_y_pos = 24, title = "Microbes C:N", lab_x="Microbes C:N")



m_i <- lm(micro_n_stocks ~ Treatment*Group, data=intensive)
m_e <- lm(micro_n_stocks ~ Treatment*Group, data=extensive)
summary(m_i)
summary(m_e)


tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/microbes_n_stocks(group).tif", width=1600, height = 500, res= 140)
ggarrange(grass_micro_stocks, forb_micro_stocks, nfix_micro_stocks, ncol=3, nrow=1, common.legend =T, legend = "right")
dev.off()

tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/microbes_general.tif", width=1600, height = 500, res= 140)
ggarrange(general_micro_stocks, general_micro_n_stocks, general_micro_cn_stocks, ncol=3, nrow=1, common.legend =T, legend = "right")
dev.off()

grass_micro_stocks <- graphs_multi(data=grass, variable=grass$micro_c_stocks , effect=grass$Treatment,
                                     letter_y_pos = 1100, title = "Microbes biomass: grasses", lab_x="Microbes C stocks (mg C/pot)")
forb_micro_stocks <- graphs_multi(data=forb, variable=forb$micro_c_stocks , effect=forb$Treatment,
                                     letter_y_pos = 1100, title = "Microbes biomass: forbs", lab_x="Microbes C stocks (mg C/pot)")
nfix_micro_stocks <- graphs_multi(data=nfix, variable=nfix$micro_c_stocks , effect=nfix$Treatment,
                                     letter_y_pos = 1100, title = "Microbes biomass: legumes", lab_x="Microbes C stocks (mg C/pot)")


tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/microbes_biomass(group).tif", width=1600, height = 500, res= 140)
ggarrange(grass_micro_stocks, forb_micro_stocks, nfix_micro_stocks, ncol=3, nrow=1, common.legend =T, legend = "right")
dev.off()

#### 6. Soil ####

grass_n_stocks <- graphs_multi(data=grass, variable=grass$soil_n_stocks, effect=grass$Treatment,
                               letter_y_pos = 415, title = "Free soil N stocks: grasses", lab_x="Soil N stocks (mg N)")
forb_n_stocks <- graphs_multi(data=forb, variable=forb$soil_n_stocks, effect=forb$Treatment,
                              letter_y_pos = 415, title = "Free soil N stocks: forbs", lab_x="Soil N stocks (mg N)")
nfix_n_stocks <- graphs_multi(data=nfix, variable=nfix$soil_n_stocks, effect=nfix$Treatment,
                              letter_y_pos = 415, title = "Free soil N stocks: N fixers", lab_x="Soil N stocks (mg N)")
all_n_stocks <- graphs_multi(data=db, variable=db$soil_n_stocks, effect=db$Treatment,
                              letter_y_pos = 415, title = "Total free soil N stocks", lab_x="Soil N stocks (mg N)")


tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/soilN.tif", width=1100, height = 1000, res= 140)
ggarrange(all_n_stocks, grass_n_stocks, forb_n_stocks, nfix_n_stocks, ncol=2, nrow=2, common.legend =T, legend = "right")
dev.off()

m_i <- lm(soil_n_stocks ~ Treatment*Group, data=intensive)
m_e <- lm(soil_n_stocks ~ Treatment*Group, data=extensive)
summary(m_i)
summary(m_e)

#### 7. PCA ####
library(factoextra)
colnames(db)
db$T_G <- paste(db$Treatment, db$Group, sep="_")
db$T_S <- paste(db$Treatment, db$Soil, sep="_")
db$T_G_S <- paste(db$Treatment, db$Group, db$Soil, sep="_")

db_pca <- na.exclude(db[,c(2,4,6,70,71,72,69,56,58)])

res.pca <- prcomp(db_pca[,7:9], scale = TRUE)

fviz_eig(res.pca)

fviz_pca_var(res.pca,
             col.var = "contrib", # Color by contributions to the PC
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE     # Avoid text overlapping
)


pca1 <- fviz_pca_biplot(res.pca, label = "var", habillage=db_pca$T_S,
                        addEllipses=TRUE, ellipse.type = "confidence",
                        col.ind = "white",
                        palette = c("tan1","dodgerblue3",
                                    "tan1","dodgerblue3",
                                    "tan1","dodgerblue3",
                                    "tan1","dodgerblue3"),
                        ggtheme = theme_minimal())

tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/PCA_N.tif", width=900, height = 800, res= 120)
pca1
dev.off()

#### 8. N budget ####
db_first <- read.xlsx("~/Desktop/WSL/Experiment/First cut (20-06-24).xlsx")
db <- merge(db, db_first[,c(1,7)], by="Code")
db$first_cut_stocks <- db$AG_biomass_dry.y*db$AG_N*10
db$biomass_1and2 <- db$first_cut_stocks+db$biomass_n_stocks
colnames(db)

plot(db$biomass_1and2, db$biomass_n_stocks)

comp_db1 <- db[,c(1:8,50)] #50 if final, 76 if biomass accumulated
comp_db1$comp <- "Biomas"
colnames(comp_db1)[9] <- "Nitrogen"
comp_db2 <- db[,c(1:8,42)]
comp_db2$comp <- "Soil"
colnames(comp_db2) <- colnames(comp_db1)
comp_db3 <- db[,c(1:8,44)]
comp_db3$comp <- "Microbes"
colnames(comp_db3) <- colnames(comp_db1)
comp_db <- rbind(comp_db1, comp_db2, comp_db3)

comp_db_int <- subset(comp_db, comp_db$Soil == "Int")
comp_db_ext <- subset(comp_db, comp_db$Soil == "Ext")

int <- ggplot(data=comp_db_int, aes(x=Treatment, y=Nitrogen, fill=comp))+
  geom_bar(stat = "identity", position=position_dodge())+
  theme_bw()+
  ylim(0,400)+
  ggtitle("Intensively managed soil")

ext <- ggplot(data=comp_db_ext, aes(x=Treatment, y=Nitrogen, fill=comp))+
  geom_bar(stat = "identity", position=position_dodge())+
  theme_bw()+
  ylim(0,400)+
  ggtitle("Extensively managed soil")
# 
tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/barplot_by_soil.tif", width=1200, height = 700, res= 120)
ggarrange(int, ext, ncol=2, nrow=1, common.legend =T, legend = "right")
dev.off()

comp_db_grass_int <- subset(comp_db_int, comp_db_int$Group == "Grass")
comp_db_grass_ext <- subset(comp_db_ext, comp_db_ext$Group == "Grass")
comp_db_forb_int <- subset(comp_db_int, comp_db_int$Group == "Forb")
comp_db_forb_ext <- subset(comp_db_ext, comp_db_ext$Group == "Forb")
comp_db_nfix_int <- subset(comp_db_int, comp_db_int$Group == "Nfix")
comp_db_nfix_ext <- subset(comp_db_ext, comp_db_ext$Group == "Nfix")

grass_int <- ggplot(data=comp_db_grass_int, aes(x=Treatment, y=Nitrogen, fill=comp))+
  geom_bar(stat = "identity", position=position_dodge())+
  # geom_bar(stat = "identity")+
  theme_bw()+
  ylim(0,410)+
  ylab("Nitrogen (mg)")+
  ggtitle("Grasses in intensively managed soil")

grass_ext <- ggplot(data=comp_db_grass_ext, aes(x=Treatment, y=Nitrogen, fill=comp))+
  geom_bar(stat = "identity", position=position_dodge())+
  # geom_bar(stat = "identity")+
  theme_bw()+
  ylim(0,410)+
  ylab("Nitrogen (mg)")+
  ggtitle("Grasses in extensively managed soil")

forb_int <- ggplot(data=comp_db_forb_int, aes(x=Treatment, y=Nitrogen, fill=comp))+
  geom_bar(stat = "identity", position=position_dodge())+
  # geom_bar(stat = "identity")+
  theme_bw()+
  ylim(0,410)+
  ylab("Nitrogen (mg)")+
  ggtitle("Forbs in intensively managed soil")

forb_ext <- ggplot(data=comp_db_forb_ext, aes(x=Treatment, y=Nitrogen, fill=comp))+
  geom_bar(stat = "identity", position=position_dodge())+
  # geom_bar(stat = "identity")+
  theme_bw()+
  ylim(0,410)+
  ylab("Nitrogen (mg)")+
  ggtitle("Forbs in extensively managed soil")

nfix_int <- ggplot(data=comp_db_nfix_int, aes(x=Treatment, y=Nitrogen, fill=comp))+
  geom_bar(stat = "identity", position=position_dodge())+
  # geom_bar(stat = "identity")+
  theme_bw()+
  ylim(0,410)+
  ylab("Nitrogen (mg)")+
  ggtitle("N fixers in intensively managed soil")

nfix_ext <- ggplot(data=comp_db_nfix_ext, aes(x=Treatment, y=Nitrogen, fill=comp))+
  geom_bar(stat = "identity", position=position_dodge())+
  # geom_bar(stat = "identity")+
  theme_bw()+
  ylim(0,410)+
  ylab("Nitrogen (mg)")+
  ggtitle("N fixers in extensively managed soil")

tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/N_budget_group.tif", width=1600, height = 1000, res= 120)
ggarrange(grass_int, forb_int, nfix_int, grass_ext,forb_ext, nfix_ext, ncol=3, nrow=2, common.legend =T, legend = "right")
dev.off()

plot(db$biomass_1and2, db$biomass_n_stocks)

#### 9. Correlation ####

db$treatment_soil <- paste(db$Treatment, db$Soil, sep="_")
int <- subset(db, db$Soil == "Int")
ext <- subset(db, db$Soil == "Ext")

grass <- subset(db, db$Group == "Grass")
grass$Treatment<- factor(grass$Treatment, levels = c("C", "D", "H", "HD"))
forb <- subset(db, db$Group == "Forb")
forb$Treatment<- factor(forb$Treatment, levels = c("C", "D", "H", "HD"))
nfix <- subset(db, db$Group == "Nfix")
nfix$Treatment<- factor(nfix$Treatment, levels = c("C", "D", "H", "HD"))

m1 <- lm(micro_n_stocks ~ plant_n_stocks*treatment_soil, data=db)
summary(m1)

m1 <- lmer(micro_n_stocks ~ plant_n_stocks + (1|Species) + (1|Treatment), data=grass)
summary(m1)

m2 <- lmer(micro_n_stocks ~ plant_n_stocks + (1|Species) + (1|Treatment), data=forb)
summary(m2)

m3 <- lmer(micro_n_stocks ~ plant_n_stocks + (1|Species) + (1|Treatment), data=nfix)
summary(m3)

m4 <- lmer(micro_n_stocks ~ plant_n_stocks*Group + (1|Soil) + (1|Treatment) + (1|Species), data=db)
sum <- summary(m4)


table <- m4 %>%
  +   tbl_regression(label=list(plant_n_stocks = "Plant N stocks"))

plot_model(m4, type = "pred", terms = c("plant_n_stocks", "Group"),
                     colors=c("#ffb563","#257dbe", "#be2542"),se=F, p.val="wald")+
  theme_classic() +
  ggtitle("Plant vs Microbes interactions")+
  ylab("Microbial N stocks")+
  xlab("Plant N stocks")

m5 %>% tbl_regression(label=list(plant_n_stocks = "Plant N stocks"))

m5 <- lmer(micro_n_stocks ~ plant_n_stocks*Soil + (1|Treatment) + (1|Species), data=grass)
summary(m5)
m6 <- lmer(micro_n_stocks ~ plant_n_stocks*Soil + (1|Treatment) + (1|Species), data=forb)
summary(m6)
m7 <- lmer(micro_n_stocks ~ plant_n_stocks*Soil + (1|Treatment) + (1|Species), data=nfix)
summary(m7)

plot_model(m5, type = "pred", terms = c("plant_n_stocks", "Soil"),
           colors=c("#ffb563","#257dbe", "#be2542"),se=F, p.val="wald")+
  theme_classic() +
  ggtitle("Plant vs Microbes interactions in grasses")+
  ylab("Microbial N stocks")+
  xlab("Plant N stocks")


m4 <- lmer(micro_n_stocks ~ plant_n_stocks*Group + (1|Soil), data=c)
summary(m4)
m5 <- lmer(micro_n_stocks ~ plant_n_stocks*Group + (1|Species), data=d)
m6 <- lmer(micro_n_stocks ~ plant_n_stocks*Group + (1|Species), data=h)

library(sjPlot)
c_plot <- plot_model(m4, type = "pred", terms = c("plant_n_stocks", "Group"),
                        se=F, show.data = TRUE)+
            theme_classic() +
            ggtitle("Plant vs Microbes: Control")+
            ylab("Microbial N stocks")+
            xlab("Plant N stocks")
c_plot

d_plot <- plot_model(m5, type = "pred", terms = c("plant_n_stocks", "Group"),
                     colors=c("#ffb563","#257dbe", "#be2542"),se=T, show.data = TRUE)+
  theme_classic() +
  ggtitle("Plant vs Microbes: Drought")+
  ylab("Microbial N stocks")+
  xlab("Plant N stocks")

h_plot <- plot_model(m6, type = "pred", terms = c("plant_n_stocks", "Group"),
                     colors=c("#ffb563","#257dbe", "#be2542"),se=T, show.data = TRUE)+
  theme_classic() +
  ggtitle("Plant vs Microbes: Warming")+
  ylab("Microbial N stocks")+
  xlab("Plant N stocks")

tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/microbes_n_stocks_corr.tif", width=1400, height = 500, res= 110)
ggarrange(c_plot, d_plot, h_plot, ncol=3, nrow=1, common.legend =T, legend = "right")
dev.off()


g <- ggplot(grass,aes(y = micro_n_stocks, x = plant_n_stocks)) +
  geom_point(aes(colour=Treatment), alpha=0.5) +
  geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
  geom_smooth(aes(colour=Treatment),method = "lm", fill = NA, linetype=5)+
  theme_bw()+
  scale_color_manual(values=c("#ca0020","#f4a582","#92c5de", "#0571b0", "#404040" ))+
  # scale_color_brewer(palette = "RdBu")+ #BrBG, PiYG, PRGn, PuOr, RdBu, RdGy, RdYlBu, RdYlGn, Spectral
  ylim(c(0,205))+
  xlim(c(0,300))+
  ylab("Microbial N stocks")+
  xlab("Plant N stocks")+
  annotate(geom="text", x=230, y=190, label="y = 102.51 - 0.35x \n p = 0.002")+
  # stat_regline_equation()+
  ggtitle("Grasses")
  # stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "*`,`~")),
  #          label.x.npc = "centre")
g

f <- ggplot(forb,aes(y = micro_n_stocks, x = plant_n_stocks)) +
  geom_point(aes(colour=Treatment), alpha=0.5) +
  geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
  geom_smooth(aes(colour=Treatment),method = "lm", fill = NA, linetype=5)+
  theme_bw()+
  scale_color_manual(values=c("#ca0020","#f4a582","#92c5de", "#0571b0", "#404040" ))+
  ylim(c(0,205))+
  xlim(c(0,300))+
  annotate(geom="text", x=230, y=190, label="y = 40-36 + 0.54x \n p < 0.001")+
  ylab("Microbial N stocks")+
  xlab("Plant N stocks")+
  # stat_regline_equation()+
  ggtitle("Forbs")
  # stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "*`,`~")),
  #          label.x.npc = "centre")
f

n <- ggplot(nfix,aes(y = micro_n_stocks, x = plant_n_stocks)) +
  geom_point(aes(colour=Treatment), alpha=0.5) +
  geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
  geom_smooth(aes(colour=Treatment),method = "lm", fill = NA, linetype=5)+
  theme_bw()+
  scale_color_manual(values=c("#ca0020","#f4a582","#92c5de", "#0571b0", "#404040" ))+
  ylim(c(0,205))+
  xlim(c(0,300))+
  ylab("Microbial N stocks")+
  xlab("Plant N stocks")+
  annotate(geom="text", x=230, y=190, label="y = 52.21 + 0.22x \n p = 0.003")+
  # stat_regline_equation()+
  ggtitle("Legumes")
  # stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "*`,`~")),
  #          label.x.npc = "centre")
n

tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/microbes_n_stocks_corr.tif", width=1400, height = 500, res= 110)
ggarrange(g,f, n, ncol=3, nrow=1, common.legend =T, legend = "right")
dev.off()




#### 10. Explaining correlation ####

db$ratio <- db$plant_n_stocks/db$micro_n_stocks

general <- ggplot(db,aes(y = micro_n_stocks, x = plant_n_stocks, colour = Group)) +
  geom_point() + 
  # geom_smooth(method = "lm", fill = NA)+
  theme_bw()+
  # scale_color_brewer(palette = "RdBu")+ #BrBG, PiYG, PRGn, PuOr, RdBu, RdGy, RdYlBu, RdYlGn, Spectral
  ylim(c(0,300))+
  # xlim(c(0,300))+
  ylab("Microbial N stocks")+
  xlab("Plant N stocks")+
  stat_regline_equation()+
  ggtitle("General")+
  stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "*`,`~")),
           label.x.npc = "centre")
general

#### 11. Total N balance #### 

db$id <- paste(db$Treatment, db$Soil, db$Group, sep="_")

sum <- unique(db[,c(2,4,6,70)])
soil_mean <- aggregate(db$soil_n_stocks, by=list(db$id), FUN=mean, na.rm=T)
sum$soilN <- soil_mean[,2]

sum_int <- subset(sum, sum$Soil == "Int")
sum_ext <- subset(sum, sum$Soil == "Ext")

ggplot(sum, aes(x=reorder(id, soilN), y=soilN, fill=Soil))+
  geom_bar(stat="identity")+
  theme_classic()+
  coord_flip()

#### ********************* #####

#### By figures ####
library(caret)
m1 <- lm(total_biomass_dry~Treatment*Soil, data=db)
summary(m1)
imp_bio <- varImp(m1)

m2 <- lm(micro_c_stocks~Treatment*Soil, data=db)
summary(m2)
imp_micro <- varImp(m2)

m3 <- lm(plant_n_stocks~Treatment*Soil, data=db)
summary(m3)
imp_plantN <- varImp(m3)

m4 <- lm(micro_n_stocks~Treatment*Soil, data=db)
summary(m4)
imp_micro_n <- varImp(m4)

#### 2. Micro and plant biomass ####

general_biomass <- graphs_multi(data=db, variable=db$total_biomass_dry, effect=db$Treatment,
                                letter_y_pos = 17, title = "a) Total plant biomass", lab_x="Dry biomass (g/plant)")
general_micro_stocks <- graphs_multi(data=db, variable=db$micro_c_stocks , effect=db$Treatment,
                                     letter_y_pos = 1100, title = "b) Total microbial biomass", lab_x="Microbial C stocks (mg C/pot)")

tiff(filename="~/Desktop/WSL/Experiment/Paper/Figures/Figure_2.tif", width=1000, height = 450, res= 120)
ggarrange(general_biomass, general_micro_stocks, ncol=2, nrow=1, common.legend =T, legend = "right")
dev.off()

general_biomass_model <- lmer(total_biomass_dry ~ Treatment*Soil + (1|Species), data=db)
general_micro_model <- lmer(micro_c_stocks ~ Treatment*Soil + (1|Species), data=db)
s1 <- summary(general_biomass_model)
s2 <- summary(general_micro_model)

s <- as.data.frame(rbind(s1$coefficients, s2$coefficients, row.names = T))
write.xlsx(s,file= "~/Desktop/WSL/Experiment/Paper/Figures/SM/Figure_2_table.xlsx", rowNames=T)

#### 3. N stocks ####

grass_n_stocks <- graphs_multi(data=grass, variable=grass$plant_n_stocks, effect=grass$Treatment, xvoid=T,
                               letter_y_pos = 310, title = "a) Grasses", lab_x="Plant N stocks (mg N/pot)")
forb_n_stocks <- graphs_multi(data=forb, variable=forb$plant_n_stocks, effect=forb$Treatment, xvoid=T,yvoid=T,
                              letter_y_pos = 310, title = "b) Forbs", lab_x="Plant N stocks (mg N/pot)")
nfix_n_stocks <- graphs_multi(data=nfix, variable=nfix$plant_n_stocks, effect=nfix$Treatment, xvoid=T,yvoid=T,
                              letter_y_pos = 310, title = "c) Legumes", lab_x="Plant N stocks (mg N/pot)")

grass_micro_stocks <- graphs_multi(data=grass, variable=grass$micro_n_stocks, effect=grass$Treatment,
                                   letter_y_pos = 200, title = "d) Grasses", lab_x="Microbial N stocks (mg N/pot)")
forb_micro_stocks <- graphs_multi(data=forb, variable=forb$micro_n_stocks, effect=forb$Treatment, yvoid=T,
                                  letter_y_pos = 200, title = "e) Forbs", lab_x="Microbial N stocks (mg N/pot)")
nfix_micro_stocks <- graphs_multi(data=nfix, variable=nfix$micro_n_stocks, effect=nfix$Treatment, yvoid=T,
                                  letter_y_pos = 200, title = "f) Legumes", lab_x="Microbial N stocks (mg N/pot)")


tiff(filename="~/Desktop/WSL/Experiment/Paper/Figures/Figure_3.tif", width=1400, height = 900, res= 120)
ggarrange(grass_n_stocks, forb_n_stocks, nfix_n_stocks,
          grass_micro_stocks, forb_micro_stocks, nfix_micro_stocks, ncol=3, nrow=2, common.legend =T, legend = "right", heights = c(4.5,5))
dev.off()

grass_n_stocks_model <- lmer(plant_n_stocks ~ Treatment*Soil + (1|Species), data=grass)
forb_n_stocks_model <- lmer(plant_n_stocks ~ Treatment*Soil + (1|Species), data=forb)
nfix_n_stocks_model <- lmer(plant_n_stocks ~ Treatment*Soil + (1|Species), data=nfix)
grass_micro_stocks_model <- lmer(micro_n_stocks ~ Treatment*Soil + (1|Species), data=grass)
forb_micro_stocks_model <- lmer(micro_n_stocks ~ Treatment*Soil + (1|Species), data=forb)
nfix_micro_stocks_model <- lmer(micro_n_stocks ~ Treatment*Soil + (1|Species), data=nfix)

s1 <- summary(grass_n_stocks_model)
s2 <- summary(forb_n_stocks_model)
s3 <- summary(nfix_n_stocks_model)
s4 <- summary(grass_micro_stocks_model)
s5 <- summary(forb_micro_stocks_model)
s6 <- summary(nfix_micro_stocks_model)

s <- as.data.frame(rbind(s1$coefficients, s2$coefficients, s3$coefficients, s4$coefficients, s5$coefficients, s6$coefficients, row.names=T))
write.xlsx(s,file= "~/Desktop/WSL/Experiment/Paper/Figures/SM/Figure_3_table.xlsx", rowNames=T)

#### 4. Soil N ####
percent <- mean(na.exclude((db$soil_nitrate_stocks/db$soil_n_stocks)*100))
db$percent <- (db$soil_nitrate_stocks/db$soil_n_stocks)*100

grass_n_stocks <- graphs_multi(data=grass, variable=grass$soil_n_stocks, effect=grass$Treatment,
                               letter_y_pos = 415, title = "d) Extractable soil N stocks: grasses", lab_x="Soil N stocks (mg N/pot)")
forb_n_stocks <- graphs_multi(data=forb, variable=forb$soil_n_stocks, effect=forb$Treatment,
                              letter_y_pos = 415, title = "e) Extractable soil N stocks: forbs", lab_x="Soil N stocks (mg N/pot)")
nfix_n_stocks <- graphs_multi(data=nfix, variable=nfix$soil_n_stocks, effect=nfix$Treatment,
                              letter_y_pos = 415, title = "f) Extractable soil N stocks: legumes", lab_x="Soil N stocks (mg N/pot)")
all_n_stocks <- graphs_multi(data=db, variable=db$soil_n_stocks, effect=db$Treatment, xvoid=T,
                             letter_y_pos = 415, title = "a) Extractable soil N stocks", lab_x="Soil N stocks (mg N/pot)")
all_nitrate_stocks <- graphs_multi(data=db, variable=db$soil_nitrate_stocks, effect=db$Treatment, xvoid=T,
                             letter_y_pos = 250, title = "b) Soil nitrate stocks", lab_x="Soil nitrate stocks (mg NO3-N/pot)")
all_percent <- graphs_multi(data=db, variable=db$percent, effect=db$Treatment, xvoid=T,
                            letter_y_pos = 100, title = "c) Nitrate percentage in soil N", lab_x="Nitrate % in soil N")

tiff(filename="~/Desktop/WSL/Experiment/Paper/Figures/Figure_4_soilN.tif", width=1400, height = 900, res= 120)
ggarrange(all_n_stocks, all_nitrate_stocks, all_percent, grass_n_stocks, forb_n_stocks, nfix_n_stocks, ncol=3, nrow=2, common.legend =T, legend = "right")
dev.off()

all_n_stocks_model <- lmer(soil_n_stocks ~ Treatment*Soil + (1|Species), data=db)
grass_n_stocks_model <- lmer(soil_n_stocks ~ Treatment*Soil + (1|Species), data=grass)
forb_n_stocks_model <- lmer(soil_n_stocks ~ Treatment*Soil + (1|Species), data=forb)
nfix_n_stocks_model <- lmer(soil_n_stocks ~ Treatment*Soil + (1|Species), data=nfix)

s1 <- summary(all_n_stocks_model)
s2 <- summary(grass_n_stocks_model)
s3 <- summary(forb_n_stocks_model)
s4 <- summary(nfix_n_stocks_model)

s <- as.data.frame(rbind(s1$coefficients, s2$coefficients, s3$coefficients, s4$coefficients, row.names=T))
write.xlsx(s,file= "~/Desktop/WSL/Experiment/Paper/Figures/SM/Figure_4_table.xlsx", rowNames=T)

#### 4b. NO3 ####
grass_n_stocks <- graphs_multi(data=grass, variable=grass$soil_nitrate_stocks, effect=grass$Treatment,
                               letter_y_pos = 250, title = "b) Soil nitrate stocks: grasses", lab_x="Soil N stocks (mg N/pot)")
forb_n_stocks <- graphs_multi(data=forb, variable=forb$soil_nitrate_stocks, effect=forb$Treatment,
                              letter_y_pos = 250, title = "c) Soil nitrate stocks: forbs", lab_x="Soil N stocks (mg N/pot)")
nfix_n_stocks <- graphs_multi(data=nfix, variable=nfix$soil_nitrate_stocks, effect=nfix$Treatment,
                              letter_y_pos = 250, title = "d) Soil nitrate stocks: legumes", lab_x="Soil N stocks (mg N/pot)")


tiff(filename="~/Desktop/WSL/Experiment/Paper/Figures/Figure_5_soilnitrate.tif", width=1000, height = 900, res= 120)
ggarrange(all_n_stocks, grass_n_stocks, forb_n_stocks, nfix_n_stocks, ncol=2, nrow=2, common.legend =T, legend = "right")
dev.off()

tiff(filename="~/Desktop/WSL/Experiment/Paper/Figures/Figure_5_soilnitrate2.tif", width=1000, height = 450, res= 120)
ggarrange(all_n_stocks, all_percent, ncol=2, nrow=1, common.legend =T, legend = "right")
dev.off()

percent <- mean(na.exclude((db$soil_nitrate_stocks/db$soil_n_stocks)*100))
db$percent <- (db$soil_nitrate_stocks/db$soil_n_stocks)*100

all_n_stocks_model <- lmer(soil_nitrate_stocks ~ Treatment*Soil + (1|Species), data=db)
all_percent_model <- lmer(percent ~ Treatment*Soil + (1|Species), data=db)
s1 <- summary(all_n_stocks_model)
s2 <- summary(all_percent_model)

s <- as.data.frame(rbind(s1$coefficients, s2$coefficients, row.names=T))
write.xlsx(s,file= "~/Desktop/WSL/Experiment/Paper/Figures/SM/Figure_5_table.xlsx", rowNames=T)

m1 <- lmer(percent ~ Treatment + Soil + (1|Species), data=db)
summary(m1)

colnames(db)
soil_n_db <- db[,c(1,2,4,43)]
soil_n_db$Fraction <- "Soil N"
soil_nit_db <- db[,c(1,2,4,44)]
soil_nit_db$Fraction <- "Nitrate"
colnames(soil_nit_db) <- colnames(soil_n_db)

soil_db <- rbind(soil_n_db, soil_nit_db)
soil_db_int <- subset(soil_db, soil_db$Soil == "Int")
soil_db_ext <- subset(soil_db, soil_db$Soil == "Ext")

int <- ggplot(data=soil_db_int, aes(x=Treatment, y=soil_n_stocks, fill=Cat))+
  geom_bar(stat = "identity", position=position_dodge())+
  theme_bw()+
  ylim(0,400)+
  ggtitle("Intensively managed soil")

ext <- ggplot(data=soil_db_ext, aes(x=Treatment, y=soil_n_stocks, fill=Cat))+
  geom_bar(stat = "identity", position=position_dodge())+
  theme_bw()+
  ylim(0,400)+
  ggtitle("Extensively managed soil")

# tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/barplot_by_soil.tif", width=1200, height = 700, res= 120)
# ggarrange(int, ext, ncol=2, nrow=1, common.legend =T, legend = "right")
# dev.off()

graphs_bar <- function(data, variable, letter_y_pos, effect, title, lab_x){
  anova <- aov(variable ~ effect*Fraction, data = data)
  tukey <- TukeyHSD(anova)
  cld <- multcompLetters4(anova, tukey)
  letters <- cld[["effect:Cat"]][["Letters"]]
  target <- c("C:Nitrate", "C:Nitrogen", "D:Nitrate", "D:Nitrogen", "W:Nitrate", "W:Nitrogen","WD:Nitrate", "WD:Nitrogen")
  letters <- letters[match(target, names(letters))]
  plot <- ggplot(data=data, aes(x=effect, y=variable, fill=Fraction))+
    geom_bar(stat = "identity", position=position_dodge())+
    # geom_dotplot(binaxis='y', stackdir='center', dotsize=0.4, position=position_dodge(0.8))+
    # geom_jitter(shape=16, position=position_jitter(0.8))+
    theme_bw()+
    # scale_fill_brewer(palette = "Set1")+ #BrBG, PiYG, PRGn, PuOr, RdBu, RdGy, RdYlBu, RdYlGn, Spectral
    ggtitle(title)+
    # ylim(c(0,17))+
    xlab("Treatment")+
    annotate("text", x = 0.8, y = letter_y_pos, label = letters[1], fontface = "bold")+ #C:Int
    annotate("text", x = 1.2, y = letter_y_pos, label = letters[2], fontface = "bold")+ #C:Ext
    annotate("text", x = 1.8, y = letter_y_pos, label = letters[3], fontface = "bold")+ #W:Int
    annotate("text", x = 2.2, y = letter_y_pos, label = letters[4], fontface = "bold")+ #W:Ext
    annotate("text", x = 2.8, y = letter_y_pos, label = letters[5], fontface = "bold")+ #C:Int
    annotate("text", x = 3.2, y = letter_y_pos, label = letters[6], fontface = "bold")+ #C:Ext
    annotate("text", x = 3.8, y = letter_y_pos, label = letters[7], fontface = "bold")+ #W:Int
    annotate("text", x = 4.2, y = letter_y_pos, label = letters[8], fontface = "bold")+ #W:Ext
    ylab(lab_x)
  return(plot)
}

all_n_stocks <- graphs_bar(data=soil_db, variable=soil_db$soil_n_stocks, effect=soil_db$Treatment,
                           letter_y_pos = 415, title = "a) Soil N vs Nitrate", lab_x="Soil N stocks (mg N/pot)")
all_n_stocks

#### 6. Interactions ####
db$propo <- db$micro_n_stocks/db$plant_n_stocks
hist(log(db$propo))
m_general <- lmer(log(propo) ~ Soil+Treatment + (1|Species), data=db)
summary(m_general)

all_propo <- graphs_multi(data=db, variable=log(db$propo), effect=db$Treatment,
                            letter_y_pos = 3.6, title = "a) Microbial:plant N", lab_x="log(microbial:plant N stocks)")
grass_propo <- graphs_multi(data=grass, variable=log(grass$propo), effect=grass$Treatment,
                          letter_y_pos = 3.6, title = "b) Microbial:plant N in grasses", lab_x="log(microbial:plant N stocks)")
forb_propo <- graphs_multi(data=forb, variable=log(forb$propo), effect=forb$Treatment,
                            letter_y_pos = 3.6, title = "c) Microbial:plant N in forbs", lab_x="log(microbial:plant N stocks)")
nfix_propo <- graphs_multi(data=nfix, variable=log(nfix$propo), effect=nfix$Treatment,
                           letter_y_pos = 3.6, title = "d) Microbial:plant N in legumes", lab_x="log(microbial:plant N stocks)")

tiff(filename="~/Desktop/WSL/Experiment/Paper/Figures/Figure_6_interactions.tif", width=1000, height = 900, res= 120)
ggarrange(all_propo, grass_propo, forb_propo, nfix_propo, ncol=2, nrow=2, common.legend =T, legend = "right")
dev.off()

all_n_stocks_model <- lmer(log(propo) ~ Treatment*Soil + (1|Species), data=db)
grass_n_stocks_model <- lmer(log(propo) ~ Treatment*Soil + (1|Species), data=grass)
forb_n_stocks_model <- lmer(log(propo) ~ Treatment*Soil + (1|Species), data=forb)
nfix_n_stocks_model <- lmer(log(propo) ~ Treatment*Soil + (1|Species), data=nfix)

s1 <- summary(all_n_stocks_model)
s2 <- summary(grass_n_stocks_model)
s3 <- summary(forb_n_stocks_model)
s4 <- summary(nfix_n_stocks_model)

s <- as.data.frame(rbind(s1$coefficients, s2$coefficients, s3$coefficients, s4$coefficients, row.names=T))
write.xlsx(s,file= "~/Desktop/WSL/Experiment/Paper/Figures/SM/Figure_6_table.xlsx", rowNames=T)

# grass$cat <- paste(grass$Treatment, grass$Soil, sep="_")
# forb$cat <- paste(forb$Treatment, forb$Soil, sep="_")
# nfix$cat <- paste(nfix$Treatment, nfix$Soil, sep="_")
# m_grass <- lmer(micro_n_stocks ~ plant_n_stocks:Treatment + (1|Species) + (1|Soil), data=grass)
# summary(m_grass)
# m_forb <- lmer(micro_n_stocks ~ plant_n_stocks:Treatment + (1|Species) + (1|Soil), data=forb)
# summary(m_forb)
# m_nfix <- lmer(micro_n_stocks ~ plant_n_stocks:Treatment + (1|Species) + (1|Soil), data=nfix)
# summary(m_nfix)
# 
# 
# grass_int <- subset(grass, grass$Soil == "Int")
# grass_ext <- subset(grass, grass$Soil == "Ext")
# m_grass_int <- lmer(micro_n_stocks ~ plant_n_stocks:Treatment + (1|Species), data=grass_int)
# summary(m_grass_int)
# gen_grass_int <- lmer(micro_n_stocks ~ plant_n_stocks + (1|Treatment) + (1|Species), data=grass_int)
# summary(gen_grass_int)
# m_grass_ext <- lmer(micro_n_stocks ~ plant_n_stocks:Treatment + (1|Species), data=grass_ext)
# summary(m_grass_ext)
# gen_grass_ext <- lmer(micro_n_stocks ~ plant_n_stocks + (1|Treatment) + (1|Species), data=grass_ext)
# summary(gen_grass_ext)
# 
# g_int <- ggplot(grass_int, aes(y = micro_n_stocks, x = plant_n_stocks)) +
#   geom_point(aes(colour=Treatment), alpha=0.5) +
#   # geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
#   geom_smooth(aes(colour=Treatment, alpha=Treatment), method = "lm", fill = NA, linetype=5)+
#   theme_bw()+
#   scale_color_manual(values=c("#0571b0","#92c5de","#f4a582","#ca0020"))+
#   scale_alpha_manual(values = c(1,0,1,0))+
#   # ylim(c(0,205))+
#   # xlim(c(0,300))+
#   ylab("Microbial N stocks")+
#   xlab("Plant N stocks")+
#   # annotate(geom="text", x=230, y=190, label="y = 102.51 - 0.35x \n p = 0.002")+
#   ggtitle("a) Grasses Int")
# g_int
# 
# g_ext <- ggplot(grass_ext, aes(y = micro_n_stocks, x = plant_n_stocks)) +
#   geom_point(aes(colour=Treatment), alpha=0.5) +
#   # geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
#   geom_smooth(aes(colour=Treatment),method = "lm", fill = NA, linetype=5)+
#   theme_bw()+
#   scale_color_manual(values=c("#0571b0","#92c5de","#f4a582","#ca0020"))+
#   # ylim(c(0,205))+
#   # xlim(c(0,300))+
#   ylab("Microbial N stocks")+
#   xlab("Plant N stocks")+
#   # annotate(geom="text", x=230, y=190, label="y = 102.51 - 0.35x \n p = 0.002")+
#   ggtitle("a) Grasses Ext")
# g_ext
# 
# forb_int <- subset(forb, forb$Soil == "Int")
# forb_ext <- subset(forb, forb$Soil == "Ext")
# m_forb_int <- lmer(micro_n_stocks ~ plant_n_stocks:Treatment + (1|Species), data=forb_int)
# summary(m_forb_int)
# gen_forb_int <- lmer(micro_n_stocks ~ plant_n_stocks + (1|Treatment) + (1|Species), data=forb_int)
# summary(gen_forb_int)
# m_forb_ext <- lmer(micro_n_stocks ~ plant_n_stocks:Treatment + (1|Species), data=forb_ext)
# summary(m_forb_ext)
# gen_forb_ext <- lmer(micro_n_stocks ~ plant_n_stocks + (1|Treatment) + (1|Species), data=forb_ext)
# summary(gen_forb_ext)
# 
# f_int <- ggplot(forb_int, aes(y = micro_n_stocks, x = plant_n_stocks)) +
#   geom_point(aes(colour=Treatment), alpha=0.5) +
#   # geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
#   geom_smooth(aes(colour=Treatment),method = "lm", fill = NA, linetype=5)+
#   theme_bw()+
#   scale_color_manual(values=c("#0571b0","#92c5de","#f4a582","#ca0020"))+
#   # ylim(c(0,205))+
#   # xlim(c(0,300))+
#   ylab("Microbial N stocks")+
#   xlab("Plant N stocks")+
#   # annotate(geom="text", x=230, y=190, label="y = 102.51 - 0.35x \n p = 0.002")+
#   ggtitle("a) Forbs Int")
# f_int
# 
# f_ext <- ggplot(forb_ext, aes(y = micro_n_stocks, x = plant_n_stocks)) +
#   geom_point(aes(colour=Treatment), alpha=0.5) +
#   # geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
#   geom_smooth(aes(colour=Treatment),method = "lm", fill = NA, linetype=5)+
#   theme_bw()+
#   scale_color_manual(values=c("#0571b0","#92c5de","#f4a582","#ca0020"))+
#   # ylim(c(0,205))+
#   # xlim(c(0,300))+
#   ylab("Microbial N stocks")+
#   xlab("Plant N stocks")+
#   # annotate(geom="text", x=230, y=190, label="y = 102.51 - 0.35x \n p = 0.002")+
#   ggtitle("a) Forbs Ext")
# f_ext
# 
# 
# nfix_int <- subset(nfix, nfix$Soil == "Int")
# nfix_ext <- subset(nfix, nfix$Soil == "Ext")
# m_nfix_int <- lmer(micro_n_stocks ~ plant_n_stocks:Treatment + (1|Species), data=nfix_int)
# summary(m_nfix_int)
# gen_nfix_int <- lmer(micro_n_stocks ~ plant_n_stocks + (1|Treatment) + (1|Species), data=nfix_int)
# summary(gen_nfix_int)
# m_nfix_ext <- lmer(micro_n_stocks ~ plant_n_stocks:Treatment + (1|Species), data=nfix_ext)
# summary(m_nfix_ext)
# gen_nfix_ext <- lmer(micro_n_stocks ~ plant_n_stocks + (1|Treatment) + (1|Species), data=nfix_ext)
# summary(gen_nfix_ext)
# 
# n_int <- ggplot(nfix_int, aes(y = micro_n_stocks, x = plant_n_stocks)) +
#   geom_point(aes(colour=Treatment), alpha=0.5) +
#   # geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
#   geom_smooth(aes(colour=Treatment),method = "lm", fill = NA, linetype=5)+
#   theme_bw()+
#   scale_color_manual(values=c("#0571b0","#92c5de","#f4a582","#ca0020"))+
#   # ylim(c(0,205))+
#   # xlim(c(0,300))+
#   ylab("Microbial N stocks")+
#   xlab("Plant N stocks")+
#   # annotate(geom="text", x=230, y=190, label="y = 102.51 - 0.35x \n p = 0.002")+
#   ggtitle("a) Legumes Int")
# n_int
# 
# n_ext <- ggplot(nfix_ext, aes(y = micro_n_stocks, x = plant_n_stocks)) +
#   geom_point(aes(colour=Treatment), alpha=0.5) +
#   # geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
#   geom_smooth(aes(colour=Treatment),method = "lm", fill = NA, linetype=5)+
#   theme_bw()+
#   scale_color_manual(values=c("#0571b0","#92c5de","#f4a582","#ca0020"))+
#   # ylim(c(0,205))+
#   # xlim(c(0,300))+
#   ylab("Microbial N stocks")+
#   xlab("Plant N stocks")+
#   # annotate(geom="text", x=230, y=190, label="y = 102.51 - 0.35x \n p = 0.002")+
#   ggtitle("a) Legumes Ext")
# n_ext
# 
# ggarrange(g_int, f_int, n_int, g_ext, f_ext, n_ext, ncol=3, nrow=2, common.legend =T, legend = "right")
# 
# 
# m_forb <- lmer(micro_n_stocks ~ plant_n_stocks + (1|cat) + (1|Species), data=forb)
# summary(m_forb)
# m_nfix <- lmer(micro_n_stocks ~ plant_n_stocks + (1|cat) + (1|Species), data=nfix)
# summary(m_nfix)
# 
# m_grass <- lmer(micro_n_stocks ~ plant_n_stocks:Treatment  + (1|Species), data=grass)
# m_grass <- lmer(micro_n_stocks ~ plant_n_stocks:Treatment + (1|Soil), data=grass)
# m_grass <- lm(micro_n_stocks ~ plant_n_stocks:Soil, data=grass)
# 
# 
# summary(m_grass)
# m_forb <- lm(micro_n_stocks ~ plant_n_stocks:Treatment, data=forb)
# summary(m_forb)
# m_nfix <- lm(micro_n_stocks ~ plant_n_stocks:Treatment, data=nfix)
# summary(m_nfix)
# 
# g_int <- ggplot(grass_int,aes(y = micro_n_stocks, x = plant_n_stocks)) +
#   geom_point(aes(colour=Treatment), alpha=0.5) +
#   geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
#   geom_smooth(aes(colour=Treatment),method = "lm", fill = NA, linetype=5)+
#   theme_bw()+
#   # scale_color_manual(values=c("black", "#0571b0","#0571b0","#92c5de","#92c5de","#f4a582","#f4a582","#ca0020","#ca0020"))+
#   scale_color_manual(values=c("#0571b0","#92c5de","#f4a582","#ca0020", "#404040" ))+
#   # scale_color_manual(values=c("#ca0020","#f4a582","#92c5de", "#0571b0", "#404040" ))+
#   # scale_color_brewer(palette = "RdBu")+ #BrBG, PiYG, PRGn, PuOr, RdBu, RdGy, RdYlBu, RdYlGn, Spectral
#   ylim(c(0,205))+
#   xlim(c(0,300))+
#   ylab("Microbial N stocks")+
#   xlab("Plant N stocks")+
#   annotate(geom="text", x=230, y=190, label="y = 102.51 - 0.35x \n p = 0.002")+
#   # stat_regline_equation()+
#   ggtitle("a) Grasses Int")
# # stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "*`,`~")),
# #          label.x.npc = "centre")
# g_int
# 
# g_ext <- ggplot(grass_ext,aes(y = micro_n_stocks, x = plant_n_stocks)) +
#   geom_point(aes(colour=Treatment), alpha=0.5) +
#   geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
#   geom_smooth(aes(colour=Treatment),method = "lm", fill = NA, linetype=5)+
#   theme_bw()+
#   # scale_color_manual(values=c("black", "#0571b0","#0571b0","#92c5de","#92c5de","#f4a582","#f4a582","#ca0020","#ca0020"))+
#   scale_color_manual(values=c("#0571b0","#92c5de","#f4a582","#ca0020", "#404040" ))+
#   # scale_color_manual(values=c("#ca0020","#f4a582","#92c5de", "#0571b0", "#404040" ))+
#   # scale_color_brewer(palette = "RdBu")+ #BrBG, PiYG, PRGn, PuOr, RdBu, RdGy, RdYlBu, RdYlGn, Spectral
#   ylim(c(0,205))+
#   xlim(c(0,300))+
#   ylab("Microbial N stocks")+
#   xlab("Plant N stocks")+
#   annotate(geom="text", x=230, y=190, label="y = 102.51 - 0.35x \n p = 0.002")+
#   # stat_regline_equation()+
#   ggtitle("a) Grasses Ext")
# # stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "*`,`~")),
# #          label.x.npc = "centre")
# g_ext
# 
# f <- ggplot(forb,aes(y = micro_n_stocks, x = plant_n_stocks)) +
#   geom_point(aes(colour=cat), alpha=0.5) +
#   geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
#   # geom_smooth(aes(colour=cat),method = "lm", fill = NA, linetype=5)+
#   geom_smooth(aes(colour=cat, linetype = cat),method = "lm", fill = NA)+
#   scale_linetype_manual(values = c(1,2,1,2,1,2,1,2))+
#   theme_bw()+
#   scale_color_manual(values=c("black", "#0571b0","#0571b0","#92c5de","#92c5de","#f4a582","#f4a582","#ca0020","#ca0020"))+
#   # scale_color_manual(values=c("#0571b0","#92c5de","#f4a582","#ca0020", "#404040" ))+
#   ylim(c(0,205))+
#   xlim(c(0,300))+
#   annotate(geom="text", x=230, y=190, label="y = 40.36 + 0.54x \n p < 0.001")+
#   ylab("Microbial N stocks")+
#   xlab("Plant N stocks")+
#   # stat_regline_equation()+
#   ggtitle("b) Forbs")
# # stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "*`,`~")),
# #          label.x.npc = "centre")
# f
# 
# n <- ggplot(nfix,aes(y = micro_n_stocks, x = plant_n_stocks)) +
#   geom_point(aes(colour=cat), alpha=0.5) +
#   geom_smooth(aes(colour="black"), method = "lm", fill = NA, size=1.3)+
#   # geom_smooth(aes(colour=cat),method = "lm", fill = NA, linetype=5)+
#   geom_smooth(aes(colour=cat, linetype = cat),method = "lm", fill = NA)+
#   scale_linetype_manual(values = c(1,2,1,2,1,2,1,2))+
#   theme_bw()+
#   scale_color_manual(values=c("black", "#0571b0","#0571b0","#92c5de","#92c5de","#f4a582","#f4a582","#ca0020","#ca0020"))+
#   # scale_color_manual(values=c("#0571b0","#92c5de","#f4a582","#ca0020", "#404040" ))+
#   ylim(c(0,205))+
#   xlim(c(0,300))+
#   ylab("Microbial N stocks")+
#   xlab("Plant N stocks")+
#   annotate(geom="text", x=230, y=190, label="y = 52.21 + 0.22x \n p = 0.003")+
#   # stat_regline_equation()+
#   ggtitle("c) Legumes")
# # stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "*`,`~")),
# #          label.x.npc = "centre")
# n
# 
# tiff(filename="~/Desktop/WSL/Experiment/Paper/v3/microbes_n_stocks_corr.tif", width=1400, height = 500, res= 130)
# ggarrange(g,f, n, ncol=3, nrow=1, common.legend =T, legend = "right")
# dev.off()
