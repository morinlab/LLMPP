library(tidyverse)

fl_genes = read_tsv("~/git/LLMPP/resources/curated/fl_genes.tsv") %>% dplyr::rename(c("FL_Tier"="Tier")) %>% select(1,2)
bl_genes = read_tsv("~/git/LLMPP/resources/curated/bl_genes.tsv") %>% dplyr::rename(c("BL_Tier"="Tier"))%>% select(1,2)
dlbcl_genes = read_tsv("~/git/LLMPP/resources/curated/dlbcl_genes.tsv") %>% dplyr::rename(c("DLBCL_Tier"="Tier"))%>% select(1,2)

bl_fl_dlbcl =  full_join(dlbcl_genes,fl_genes) %>%
  full_join(.,bl_genes) %>%
  mutate(Any_Tier1=ifelse(DLBCL_Tier==1 | FL_Tier==1|BL_Tier==1,"Yes","No"))


mcl_genes = read_tsv("~/git/LLMPP/resources/curated/mcl_genes.tsv") %>% dplyr::rename(c("MCL_Tier"="Tier"))%>% select(1,2)
pmbcl_genes = read_tsv("~/git/LLMPP/resources/curated/pmbl_genes.tsv")%>% dplyr::rename(c("PMBL_Tier"="Tier"))%>% select(1,2)
mzl_genes = read_tsv("~/git/LLMPP/resources/curated/mzl_genes.tsv") %>% dplyr::rename(c("MZL_Tier"="Tier","Gene"="gene"))%>% select(1,3)


all_genes = full_join(pmbcl_genes,fl_genes) %>%
  full_join(.,bl_genes) %>%
  full_join(.,mcl_genes) %>%
  full_join(.,dlbcl_genes) %>% 
  full_join(.,mzl_genes) 



sums = all_genes %>% select(-Gene) 

all_genes$Best_Tier = apply(sums,1,function(x){min(x,na.rm = T)})

all_genes = arrange(all_genes,Best_Tier) %>% mutate(Any_Tier1=ifelse(Best_Tier==1,"Yes","No"))

write_tsv(all_genes,file="~/git/LLMPP/resources/curated/any_tier1_BL_FL_DLBCL_MCL_MZL_PMBL.tsv")


bl_dlbcl_fl_original = read_tsv("~/git/LLMPP/resources/curated/any_tier1_BL_FL_DLBCL.tsv")
