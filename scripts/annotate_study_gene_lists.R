library(tidyverse)
library(conflicted)
conflict_prefer("select","dplyr")
conflicts_prefer(dplyr::filter)
setwd("~/git/LLMPP/")
dpath = "resources/curated/individual_study_lists/DLBCL/"
dlbcl_lists = dir(dpath)

master_dlbcl = read_tsv("resources/curated/dlbcl_genes.tsv") %>% 
  select(Gene,citekey,Tier,QC) %>% mutate(Tier=case_when(!is.na(QC) & QC == "FAIL" ~ 3,
                                                         TRUE ~ Tier)    ) %>% 
  mutate(DLBCL_Tier = Tier)


master_fl = read_tsv("resources/curated/fl_genes.tsv") %>% 
  select(Gene,citekey,Tier,QC) %>% 
  mutate(Tier=case_when(!is.na(QC) & QC == "FAIL" ~ 3,
                                                         TRUE ~ Tier)    ) %>%
  mutate(FL_Tier = Tier)

master_bl = read_tsv("resources/curated/bl_genes.tsv") %>% 
  select(Gene,citekey,Tier,QC) %>% 
  mutate(Tier=case_when(!is.na(QC) & QC == "FAIL" ~ 3,
                        TRUE ~ Tier)    ) %>%
  mutate(BL_Tier = Tier)

fl_dlbcl = full_join(master_fl,master_dlbcl,by="Gene") %>% select(Gene,FL_Tier,DLBCL_Tier)
all_3 = full_join(master_fl,master_dlbcl,by="Gene") %>% 
  full_join(.,master_bl,by="Gene") %>%
  select(Gene,BL_Tier,FL_Tier,DLBCL_Tier)
#fl_dlbcl = bind_rows(master_dlbcl,master_fl) %>% filter(Tier==1) %>% group_by(Gene) %>% slice_head(n=1)

write_tsv(all_3,file="~/Dropbox/ABCG/data/Supplemental_Table_all_genes_3_lists.tsv")

annotated = list()
for(study_list in dlbcl_lists){
  if(grepl("annotated",study_list)){
    next;
  }
  citation = str_remove(study_list,".tsv")
  
  infile = paste0(dpath,study_list)
  list_df = read_tsv(infile)
  list_df = left_join(list_df,master_dlbcl)
  outf = paste0(dpath,"annotated_",study_list) 
  list_df = list_df %>% 
    mutate(Novel = ifelse(citekey == citation,TRUE,FALSE))
  if(citation=="hubschmannMutationalMechanismsShaping2021b"){
    list_df = filter(list_df,!is.na(citekey)) #remove FL genes
  }
  print(outf)
  write_tsv(list_df,file=outf)
  annotated[[citation]]=list_df
}


for(citation in names(annotated)){
  
  annotated[[citation]] = mutate(annotated[[citation]],study=citation)
  
}

all_studies = do.call("bind_rows",annotated)


filter(all_studies,Novel==TRUE) %>% 
  group_by(Tier,study) %>% 
  summarise(total=n()) %>% arrange(study)


filter(all_studies,study=="schmitzGeneticsPathogenesisDiffuse2018a",Novel==TRUE) %>% arrange(Tier)

all_studies = mutate(all_studies,study_status=case_when(Novel==TRUE & Tier == 1 ~ "New_Tier1",
                                                        Novel==TRUE & Tier == 2 ~ "New_Tier2",
                                                        Novel==TRUE & Tier == 3 ~ "New_Tier3",
                                                        Novel==FALSE ~ "Known"))


group_by(all_studies,study_status,study) %>% summarise(total=n()) %>% arrange(study) %>% as.data.frame()

study_dates = read_tsv("resources/curated/citations_methods.tsv") %>% select(1,2,3)
study_dates = mutate(study_dates,timing=as_date(date)) %>% arrange(timing)

#format is 2012-08-27 : Rossi : MZL
make_timeline = function(gene,entity="DLBCL"){
  studies = filter(all_studies,Gene==gene) %>% pull(study)
  ordered = filter(study_dates,citekey %in% studies) %>% 
    select(citekey,date)
  ordered = mutate(ordered,name = str_remove(citekey,pattern = "[A-Z].+")) %>%
    mutate(name=str_to_title(name))
  ordered = as.data.frame(ordered)
  for(i in c(1:nrow(ordered))){
    cat(paste(ordered[i,"date"],ordered[i,"name"],entity,sep=" : "))
    cat("\n")
  }
  for(i in c(1:nrow(ordered))){
    print(ordered[i,"citekey"])
  }
}

all_studies = mutate(all_studies,year=as.numeric(str_extract(study,"2\\d{3}")))

all_studies_by_year = arrange(all_studies,year) %>%
  group_by(Gene) %>%
  slice_head(n=1)

all_1 = read_tsv("~/git/LLMPP/resources/curated/dlbcl_genes.tsv") %>% filter(Tier==1) %>% pull(Gene)%>% unique()
all_2 = read_tsv("~/git/LLMPP/resources/curated/dlbcl_genes.tsv") %>% filter(Tier==2) %>% pull(Gene) %>% unique()

chapuy_1 = filter(all_studies,study=="chapuyMolecularSubtypesDiffuse2018b",Tier==1) %>% pull(Gene)%>% unique()
chapuy_all = filter(all_studies,study=="chapuyMolecularSubtypesDiffuse2018b") %>% pull(Gene)%>% unique()
zhang_all = filter(all_studies,study=="zhangGeneticHeterogeneityDiffuse2013") %>% pull(Gene)%>% unique()
lohr_all = filter(all_studies, study=="lohrDiscoveryPrioritizationSomatic2012a") %>% pull(Gene)%>% unique()
reddy_all = filter(all_studies, study=="reddyGeneticFunctionalDrivers2017") %>% pull(Gene)%>% unique()
schmitz_all = filter(all_studies,study=="schmitzGeneticsPathogenesisDiffuse2018a") %>% pull(Gene)%>% unique()
morin_all = filter(all_studies, study=="morinFrequentMutationHistonemodifying2011") %>% pull(Gene)%>% unique()
morin_2013_all = filter(all_studies, study=="morinMutationalStructuralAnalysis2013") %>% pull(Gene)%>% unique()
alb_all = filter(all_studies, study=="albuquerqueEnhancingKnowledgeDiscovery2017a") %>% pull(Gene)%>% unique()
arthur_all = filter(all_studies,study=="arthurGenomewideDiscoverySomatic2018") %>% pull(Gene) %>% unique()
pasqualucci_all = filter(all_studies, study=="pasqualucciAnalysisCodingGenome2011") %>% pull(Gene) %>% unique()
fan_all = filter(all_studies,study=="fanComprehensiveCharacterizationDriver2020b") %>% pull(Gene)%>% unique()
h_all = filter(all_studies,study=="hubschmannMutationalMechanismsShaping2021b") %>% pull(Gene)%>% unique()

all_studies = unique(all_studies)
study_overview = pivot_wider(select(all_studies,Gene,study,Tier),
                             id_cols="Gene",names_from = "study",
                             values_from=Tier)

study_status = mutate(all_studies,status=ifelse(Novel,"Discovery","Confirmation")) %>%
  select(Gene,study,status) %>% 
  filter(Gene %in% all_1) %>%
  pivot_wider(id_cols="Gene",names_from =study,values_from=status)

study_status_rn = column_to_rownames(study_status,"Gene")


study_status2 = mutate(all_studies,status=ifelse(Novel,"Discovery","Confirmation")) %>%
  select(Gene,study,status) %>% 
  filter(Gene %in% all_2) %>%
  pivot_wider(id_cols="Gene",names_from =study,values_from=status)

study_status_rn2 = column_to_rownames(study_status2,"Gene")

study_status_rn = arrange(study_status_rn,
                            morinFrequentMutationHistonemodifying2011,
                          pasqualucciAnalysisCodingGenome2011,
                            lohrDiscoveryPrioritizationSomatic2012a,
                            zhangGeneticHeterogeneityDiffuse2013,
                            morinMutationalStructuralAnalysis2013,
                            albuquerqueEnhancingKnowledgeDiscovery2017a,
                            reddyGeneticFunctionalDrivers2017,
                            schmitzGeneticsPathogenesisDiffuse2018a,
                            chapuyMolecularSubtypesDiffuse2018b,
                            arthurGenomewideDiscoverySomatic2018,
                            fanComprehensiveCharacterizationDriver2020b,
                            hubschmannMutationalMechanismsShaping2021b)

study_status_rn2 = arrange(study_status_rn2,
                          morinFrequentMutationHistonemodifying2011,
                          pasqualucciAnalysisCodingGenome2011,
                          lohrDiscoveryPrioritizationSomatic2012a,
                          zhangGeneticHeterogeneityDiffuse2013,
                          morinMutationalStructuralAnalysis2013,
                          albuquerqueEnhancingKnowledgeDiscovery2017a,
                          reddyGeneticFunctionalDrivers2017,
                          schmitzGeneticsPathogenesisDiffuse2018a,
                          chapuyMolecularSubtypesDiffuse2018b,
                          arthurGenomewideDiscoverySomatic2018,
                          fanComprehensiveCharacterizationDriver2020b,
                          hubschmannMutationalMechanismsShaping2021b)

study_status_rn = arrange(study_status_rn,
                          hubschmannMutationalMechanismsShaping2021b,
                          fanComprehensiveCharacterizationDriver2020b,
                          arthurGenomewideDiscoverySomatic2018,
                          chapuyMolecularSubtypesDiffuse2018b,
                          schmitzGeneticsPathogenesisDiffuse2018a,
                          reddyGeneticFunctionalDrivers2017,
                          albuquerqueEnhancingKnowledgeDiscovery2017a,
                          morinMutationalStructuralAnalysis2013,
                          zhangGeneticHeterogeneityDiffuse2013,
                          lohrDiscoveryPrioritizationSomatic2012a,
                          morinFrequentMutationHistonemodifying2011
                       
                          )

gene_order = c("PIM1","CREBBP","MYD88","EZH2","CARD11",
               "FAS","BCL2","EP300","CXCR4","IL4R",
               "NFKBIZ","RRAGC",
               "MS4A1", #Rushton
               "XPO1","BRAF","PRDM1","TNFAIP3","MYC","STAT6","NFKBIE",
               "CD79B","TNFRSF14","MEF2B","B2M","GNA13","BTG1",
               "SOCS1","HIST1H1C","CD58","CD70","KLHL6","S1PR2","CIITA",
               "KMT2D","CCND3","TMEM30A","SGK1","IRF8","BCL6","BCL7A","BCL10",
               
               "ETS1","IRF4","IKZF3","ZFP36L1","BTG2","FOXO1","TP53","STAT3", #Morin
                "NOTCH1", "KLF2","GRB2","NFKBIA", #Pasqualucci
               "HIST1H1E","POU2F2","HIST1H3B","TBL1XR1","DUSP2","P2RY8",
               "ETV6","ACTB","UBE2A","HLA-B","HLA-A","KRAS","HIST1H2BC","JUNB",#Lohr
               "ARID1A","LRRN3","KLHL14","KMT2C","NOTCH2","RHOA","FBXW7","MTOR","DTX1","OSBPL10","HIST1H2BK","EBF1",# Zhang
               "CD83","CDKN2A","GNAI2","RB1","TAF1","ZNF608","MPEG1","HIST1H2AC","HIST1H1D", #morin
               "SPEN","TET2","SETD1B","BTK", #albu
               "TMSB4X","SMARCA4","MGA","ATM","BIRC6","ZNF292","DDX3X","HNRNPU","SF3B1","TOX","PIM2","PTEN", #reddy
               "ITPKB","NOL9","WEE1","GRHPR",#Schmitz
               "HLA-C","POU2AF1","HVCN1","HIST1H1B","HIST2H2BE","ZC3H12A","HIST1H2AM","LTB","SIN3A","EEF1A1", #chapuy
               "RFX7","FBXO11", #Arthur
               "ACTG1",#Fan
               
               "HLA-DMB","MEF2C" #ICGC
               
               )


#count confirmations
gene_counts = c()
for(g in gene_order){
  nconf = sum(study_status_rn[g,]=="Confirmation",na.rm = T)
  names(nconf) = g
  gene_counts = c(gene_counts,nconf)
}

row_anno = data.frame(confirmations = unname(gene_counts))
ra = HeatmapAnnotation(df=row_anno,which = "row")
study_status_rn[is.na(study_status_rn)]="NA"
Heatmap(study_status_rn[gene_order,c("morinFrequentMutationHistonemodifying2011",
                                     "pasqualucciAnalysisCodingGenome2011",
                           "lohrDiscoveryPrioritizationSomatic2012a",
                           "zhangGeneticHeterogeneityDiffuse2013",
                           "morinMutationalStructuralAnalysis2013",
                           "albuquerqueEnhancingKnowledgeDiscovery2017a",
                           "reddyGeneticFunctionalDrivers2017",
                           "schmitzGeneticsPathogenesisDiffuse2018a",
                           "chapuyMolecularSubtypesDiffuse2018b",
                           "arthurGenomewideDiscoverySomatic2018",
                           "fanComprehensiveCharacterizationDriver2020b",
                           "hubschmannMutationalMechanismsShaping2021b")],
        cluster_rows=F,
        cluster_columns = F,
        row_names_gp = gpar(fontsize=6),
        column_names_gp = gpar(fontsize=6),
        show_column_names = F,
        col = c("Confirmation"="#EDE4F4","Discovery"="#F5BCDD","NA"="white"),
        right_annotation = ra
        )
study_status_rn2[is.na(study_status_rn2)]="NA"
Heatmap(study_status_rn2[,c("morinFrequentMutationHistonemodifying2011",
                            "pasqualucciAnalysisCodingGenome2011",
                            "lohrDiscoveryPrioritizationSomatic2012a",
                                     "zhangGeneticHeterogeneityDiffuse2013",
                                     "morinMutationalStructuralAnalysis2013",
                                     "albuquerqueEnhancingKnowledgeDiscovery2017a",
                                     "reddyGeneticFunctionalDrivers2017",
                                     "schmitzGeneticsPathogenesisDiffuse2018a",
                                     "chapuyMolecularSubtypesDiffuse2018b",
                                     "arthurGenomewideDiscoverySomatic2018",
                                     "fanComprehensiveCharacterizationDriver2020b",
                                     "hubschmannMutationalMechanismsShaping2021b")],
        cluster_rows=F,
        cluster_columns = F,
        row_names_gp = gpar(fontsize=6),
        column_names_gp = gpar(fontsize=6),
        col = c("Confirmation"="#5b97c7","Discovery"="#cf8f57","NA"="white")
)



study_overview_rn = column_to_rownames(study_overview,"Gene")
study_overview_rn[is.na(study_overview_rn)]=0

study_overview_rn = arrange(study_overview_rn,
                            desc(morinFrequentMutationHistonemodifying2011),
                            desc(lohrDiscoveryPrioritizationSomatic2012a),
                            desc(zhangGeneticHeterogeneityDiffuse2013),
                            desc(morinMutationalStructuralAnalysis2013),
                            desc(albuquerqueEnhancingKnowledgeDiscovery2017a),
                            desc(reddyGeneticFunctionalDrivers2017),
                            desc(schmitzGeneticsPathogenesisDiffuse2018a),
                            desc(chapuyMolecularSubtypesDiffuse2018b),
                            desc(arthurGenomewideDiscoverySomatic2018),
                            desc(fanComprehensiveCharacterizationDriver2020b),
                            desc(hubschmannMutationalMechanismsShaping2021b)
                            )

pheatmap(study_overview_rn[,c("morinFrequentMutationHistonemodifying2011",
                              "lohrDiscoveryPrioritizationSomatic2012a",
                              "zhangGeneticHeterogeneityDiffuse2013",
                              "morinMutationalStructuralAnalysis2013",
                              "albuquerqueEnhancingKnowledgeDiscovery2017a",
                              "reddyGeneticFunctionalDrivers2017",
                              "schmitzGeneticsPathogenesisDiffuse2018a",
                              "chapuyMolecularSubtypesDiffuse2018b",
                              "arthurGenomewideDiscoverySomatic2018",
                              "fanComprehensiveCharacterizationDriver2020b",
                              "hubschmannMutationalMechanismsShaping2021b")],cluster_rows=F,cluster_cols = F)

ggVennDiagram(list(Chapuy2018=chapuy_all,
            Lohr2012=lohr_all,
            #Morin2011=morin_all,
            Reddy2017=reddy_all,
            #Albuquerque2017=alb_all,
            Zhang2013 = zhang_all,
            Pasqualucci2011=pasqualucci_all,
            #Morin2013=morin_2013_all,
            #Arthur2018=arthur_all,
            Fan2020=fan_all,
            Schmitz2018=schmitz_all),force_upset = T)


ggVennDiagram(list(Chapuy2018=chapuy_all,
                   Lohr2012=lohr_all,
                   #Morin2011=morin_all,
                   Reddy2017=reddy_all,
                   #Albuquerque2017=alb_all,
                   Zhang2013 = zhang_all,
                   Pasqualucci2011=pasqualucci_all,
                   Morin2013=morin_2013_all,
                   Arthur2018=arthur_all,
                   Fan2020=fan_all,
                   Schmitz2018=schmitz_all),
              force_upset = T,nintersects = 15)

vo = Venn(list(`2018_Chapuy`=chapuy_all,
                             `2012_Lohr`=lohr_all,
                             `2011_Morin`=morin_all,
                             `2017_Reddy`=reddy_all,
                             `2017_Albuquerque`=alb_all,
                             `2013_Zhang` = zhang_all,
                             `2011_Pasqualucci`=pasqualucci_all,
                             `2013_Morin`=morin_2013_all,
                             `2018_Arthur`=arthur_all,
                             `2020_Fan`=fan_all,
               `2021_Hubschmann`=h_all,
                             `2018_Schmitz`=schmitz_all))

#All genes
plot_upset(vo,nintersects = 34,order.set.by = "name",relative_height = 0.55) 

#Tier 1 only
vo = Venn(list(`2018_Chapuy`=chapuy_all[chapuy_all %in% all_1],
               `2012_Lohr`=lohr_all[lohr_all %in% all_1],
               `2011_Morin`=morin_all[morin_all %in% all_1],
               `2017_Reddy`=reddy_all[reddy_all %in% all_1],
               `2017_Albuquerque`=alb_all[alb_all %in% all_1],
               `2013_Zhang` = zhang_all[zhang_all %in% all_1],
               `2011_Pasqualucci`=pasqualucci_all[pasqualucci_all %in% all_1],
               `2013_Morin`=morin_2013_all[morin_2013_all %in% all_1],
               `2018_Arthur`=arthur_all[arthur_all %in% all_1],
               `2020_Fan`=fan_all[fan_all %in% all_1],
               `2021_Hubschmann`=h_all[h_all %in% all_1],
               `2018_Schmitz`=schmitz_all[schmitz_all %in% all_1]))



plot_upset(vo,nintersects = 34,order.set.by = "name",relative_height = 0.55) 




filter(all_studies_by_year,year<2012, citekey!="pasqualucciAnalysisCodingGenome2011")%>% 
  group_by(Tier) %>% tally() %>% mutate(total=sum(n))


filter(all_studies_by_year,year<2012) %>% 
  group_by(Tier) %>% tally() %>% mutate(total=sum(n))


filter(all_studies_by_year,year<2013) %>% 
  group_by(Tier) %>% tally()  %>% mutate(total=sum(n))

#Zhang
filter(all_studies_by_year,year<2017, study!= "morinMutationalStructuralAnalysis2013") %>% 
  group_by(Tier) %>% tally()  %>% mutate(total=sum(n))

filter(all_studies_by_year,year<2017) %>% 
  group_by(Tier) %>% tally()  %>% mutate(total=sum(n))

#Albuquerque
filter(all_studies_by_year,year<2018, study!= "reddyGeneticFunctionalDrivers2017") %>% 
  group_by(Tier) %>% tally()  %>% mutate(total=sum(n))


filter(all_studies_by_year,year<2018) %>% 
  group_by(Tier) %>% tally()  %>% mutate(total=sum(n))

filter(all_studies_by_year,year<2020, !citekey %in% c("arthurGenomewideDiscoverySomatic2018","chapuyMolecularSubtypesDiffuse2018b")) %>% 
  group_by(Tier) %>% tally()  %>% mutate(total=sum(n))


filter(all_studies_by_year,year<2020, !citekey %in% c("arthurGenomewideDiscoverySomatic2018")) %>% 
  group_by(Tier) %>% tally()  %>% mutate(total=sum(n))


filter(all_studies_by_year,year<2020) %>% 
  group_by(Tier) %>% tally()  %>% mutate(total=sum(n))


filter(all_studies_by_year,year<2021) %>% 
  group_by(Tier) %>% tally()  %>% mutate(total=sum(n))



filter(all_studies_by_year,year<2024) %>% 
  group_by(Tier) %>% tally()  %>% mutate(total=sum(n))


filter(all_studies_by_year,is.na(Tier))


ggVennDiagram(list(
  `Tier1\nDLBCL` = all_1,
  `Morin\n2011`= morin_all,
 
  `Pasqualucci\n2011`=pasqualucci_all, 
  `Lohr\n2012`=lohr_all,
  `Zhang\n2013` = zhang_all,
  `Morin\n2013`=morin_2013_all,
  
 
  `Albuquerque\n2017`=alb_all,
  `2018_Arthur`=arthur_all,
  `2020_Fan`=fan_all
),label = "none") + 
  scale_fill_gradient(low="white",high="red") 
ggsave("~/Dropbox/ABCG/Figures/flower_1.pdf")


ggVennDiagram(list(
  `Tier 1 DLBCL`= all_1,
  `Reddy\n2017`=reddy_all,
  `Schmitz\n2018`=schmitz_all,
  `Chapuy\n2018`=chapuy_all,
  `Arthur\n2018`=arthur_all,
  `Fan\n2020`=fan_all,
  `Hubschmann\n2021`=h_all
  
),label = "none") + scale_fill_gradient(low="white",
                                        high="blue")
ggsave("~/Dropbox/ABCG/Figures/flower_2.pdf")

#subtract genes unique only to one set

morin_u = morin_all[!morin_all %in% c(reddy_all,
                                      schmitz_all,
                                      chapuy_all,
                                      arthur_all,
                                      fan_all,
                                      h_all)]


counts = table(c(reddy_all,schmitz_all,morin_all,
        chapuy_all,arthur_all,fan_all,h_all,
        morin_2013_all,zhang_all,lohr_all,
        pasqualucci_all,alb_all))

length(counts[counts>1])
#153

tier1_start = counts[counts>1]

tier1_start_not_tier1 = names(tier1_start)[!names(tier1_start) %in% all_1]

tier1_not_tier1_start = all_1[!all_1 %in% names(tier1_start)]

ggVennDiagram(list("Reddy"=reddy_all,"NoOrphans"=names(tier1_start)))

#Tier 1 genes not in more than 1 of the 12 studies:

#HIST1H1B
#HIST1H2AM
#HIST2H2BE
#based on other paralogs

#HLA-DMB
#based on biology

#HNRNPU
# cite one of Annies abstracts

#ITPKB
#LTB
#MEF2C
# Dreval?

# Wright?
#NOL9
#POU2AF1
#RFX7
#WEE1

#MGA
#???

#MIR142
#find the study that originally described this

#MS4A1
#Rushton

#NFKBIZ
#cite ICGC paper (Rheinbay?)




######## Not in Tier 1
#"ANKRD17" "ARID5B"  "ATR"     "BTBD3"   "CD274"   "CD44"   
#[7] "CD74"    "CDH8"    "DDX10"   "DLGAP1"  "DMXL1"   "DSG4"   
#[13] "FLNC"    "FUBP1"   "ID3"     "IGLL5"   
# "IKBKB"   "INO80"  
#[19] "JAK3"    "KDR"     "LYN"     "MAP2K1"  "NF1"     "NFKB2"  
#[25] "NGFR"    "PCDH7"   "PDE4DIP" "PDS5B"   "PHF6"    "PIK3CD" 
#[31] "PIK3R1"  "PRKCB"   "PRKDC"   "SCYL1"   "SETD2"   "SLC38A8"
#[37] "SMEK1"   "TLR2"    "TNF"     "UBR5"    "UNC13B"  "UNC5D"  
#[43] "YY1"     "ZEB2"   

#153 vs all sets
#Reddy 104
ggVennDiagram(list("Reddy"=reddy_all,"NoOrphans"=names(tier1_start)))
# Chapuy 80
ggVennDiagram(list("Chapuy"=chapuy_all,"NoOrphans"=names(tier1_start)))
# Lohr 42
ggVennDiagram(list("Lohr"=lohr_all,"NoOrphans"=names(tier1_start)))
# Morin 37
ggVennDiagram(list("Morin"=morin_all,"NoOrphans"=names(tier1_start)))
# Schmitz 58
ggVennDiagram(list("Schmitz"=schmitz_all,"NoOrphans"=names(tier1_start)))

# Fan 60
ggVennDiagram(list("Fan"=fan_all,"NoOrphans"=names(tier1_start)))

# Zhang 56
ggVennDiagram(list("Zhang"=zhang_all,"NoOrphans"=names(tier1_start)))
# Hubschmann 66
ggVennDiagram(list("Schmitz"=h_all,"NoOrphans"=names(tier1_start)))
# Morin 2013 49
ggVennDiagram(list("Schmitz"=morin_2013_all,
                   "NoOrphans"=names(tier1_start)))


ggVennDiagram(list("Reddy"=reddy_all,"Zhang"=zhang_all,
                   "NoOrphans"=names(tier1_start)))


#which genes from the naive intersect are in ONLY Reddy and Zhang?
names(tier1_start)[names(tier1_start) %in% zhang_all & 
                     names(tier1_start) %in% reddy_all &
                     tier1_start == 2]



study_naive_count = group_by(all_studies,Gene) %>% 
  tally() %>% filter(n>1) 



Supp2 = group_by(all_studies,Gene) %>%
  summarise(num_studies = n(),studies=paste(study,collapse=",")) %>%
  mutate(orphan=ifelse(num_studies==1,1,0))

Supp1 = Supp2 %>% filter(num_studies==1) %>% group_by(studies) %>% summarise(orphans = sum(orphan))

Supp1 = all_studies %>% 
  group_by(.,study) %>% 
  summarise(total = n()) %>%
  left_join(Supp1,.,by=c("studies"="study")) %>% 
  mutate(orphan_rate = 100 * orphans/total)

freqs = read_tsv("~/Dropbox/ABCG/data/mutation_freqency_GAMBL.tsv")
freq_wide = pivot_wider(freqs,id_cols = Hugo_Symbol,names_from = pathology,values_from = freq)

all_3_with_freqs = left_join(all_3,freq_wide,by=c("Gene"="Hugo_Symbol"))

cds_sizes = read_tsv("~/Dropbox/ABCG/data/ensembl_cds.tsv")
cds_names = read_tsv("~/Dropbox/ABCG/data/ensembl_transcripts.tsv") %>% select(1,3,5,6) %>% filter(`Ensembl Canonical`==1)

hgnc_sizes = left_join(cds_names,cds_sizes) %>% unique() %>% select(`HGNC symbol`,`CDS Length`) %>% unique() %>% arrange(desc(`CDS Length`)) %>%
  group_by(`HGNC symbol`) %>% slice_head(n=1)


all_3_with_freqs_and_size = left_join(all_3_with_freqs,hgnc_sizes,by=c("Gene"="HGNC symbol"))

all_3_with_freqs_and_size$DLBCL_Tier = as.character(all_3_with_freqs_and_size$DLBCL_Tier)
filter(all_3_with_freqs_and_size,
       !is.na(DLBCL_Tier)) %>%
  ggplot(aes(x=DLBCL,y=`CDS Length`,colour=DLBCL_Tier)) + 
  geom_point() + theme_minimal()


filter(all_3_with_freqs_and_size,
       !is.na(DLBCL_Tier)) %>%
  ggplot(aes(y=DLBCL,x=`CDS Length`,colour=DLBCL_Tier)) + 
  geom_point() + geom_smooth(data=filter(all_3_with_freqs_and_size,DLBCL_Tier==3),method="lm") + 
  geom_text_repel(data=filter(all_3_with_freqs_and_size,Gene %in% c("KMT2C","BIRC6")),aes(label=Gene)) +
  geom_text_repel(data=filter(all_3_with_freqs_and_size,DLBCL_Tier %in% c(1,2), DLBCL > 0.07,`CDS Length`>10000),aes(label=Gene)) +
  theme_minimal()

write_tsv(all_3_with_freqs_and_size,
          file="~/Dropbox/ABCG/Supplemental/tiers_and_frequencies_with_CDS_length.tsv")
