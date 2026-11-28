
#Compare Panea (GAMBL) variant calls to Thomas

genome_meta = get_gambl_metadata() 
bl_meta = dplyr::filter(genome_meta,cohort %in% c("BL_Adult","BL_cell_lines","BL_ICGC","BL_Pediatric"))
panea_meta = get_gambl_metadata(seq_type_filter="capture") %>% dplyr::filter(cohort=="BL_panea")
bl_cases = pull(bl_meta,sample_id)
panea_cases = pull(panea_meta,sample_id)
panea_muts= get_coding_ssm(seq_type="capture") %>% dplyr::filter(Tumor_Sample_Barcode %in% panea_cases)
panea_muts = filter(panea_muts,Variant_Classification !="Silent")
panea_reported_muts = read_tsv("~/Dropbox/dumpster_fires/panea/revision 2/supplemental/S3_reported_Panea_mutations_hg38.maf")

gene_df = readxl::read_excel("~/Dropbox/BLGSP_manuscript_2021/manuscript_Blood_accepted_final/SupplementalTables_accepted.xlsx",sheet=7) %>% 
  filter(!grepl("Amp",Feature)) %>%
  filter(!grepl("Del",Feature)) %>%
  filter(!grepl("_IG$",Feature)) %>%
  mutate(Thomas_entity=ifelse(estimate<1,"BL","DLBCL")) %>%
  filter(!Feature  %in% c("NFKBIZ_UTR","BCL2_transloc","FOXO1HOTSPOT")) %>%
  mutate(Feature = str_remove(Feature,"_TSS")) %>%
  mutate(Feature=str_remove(Feature,"HOTSPOT")) %>%
  select(Feature,Thomas_entity)  %>% rename("Gene"="Feature") %>% 
  mutate(Thomas_entity = ifelse(is.na(Thomas_entity),"DLBCL",Thomas_entity)) 
#hyperlist = readxl::read_excel("~/Dropbox/BLGSP_manuscript_2021/manuscript_Blood_accepted_final/SupplementalTables_accepted.xlsx",sheet=7) %>% 
#  tail(12) %>% filter(grepl("TSS",Feature)) %>% filter(Feature!="LPP_TSS-1") %>%
#  mutate(Feature=str_remove_all(Feature,"_.+")) %>% pull(Feature)
#hyperlist = c("IGLL5",hyperlist)
panea_genelist = readxl::read_excel("~/Dropbox/dumpster_fires/panea/bloodbld2019001880-suppl2 (1).xlsx",sheet=5,skip=2) %>% filter(1 != "PVT1") %>% pull(1)

#gene_df = data.frame(Gene=c("FOXO1",genelist,hyperlist),Thomas=1) 
#gene_df = mutate(gene_df,hypermutated=ifelse(Gene %in% c(hyperlist,"MYC"),1,0))
panea_df = data.frame(Gene=panea_genelist,Panea=1)
gene_df_full = full_join(gene_df,panea_df) %>% 
  mutate(Panea=ifelse(is.na(Panea),0,Panea))

thomas_bls = readxl::read_excel("~/Dropbox/BLGSP_manuscript_2021/manuscript_Blood_accepted_final/SupplementalTables_accepted.xlsx",sheet=1) %>% pull(3) %>% unique() 
thomas_muts = readxl::read_excel("~/Dropbox/BLGSP_manuscript_2021/manuscript_Blood_accepted_final/SupplementalTables_accepted.xlsx",sheet=6) %>% 
  dplyr::filter(Variant_Classification !="Silent")

#collapse patients per gene
thomas_muts_collapsed = filter(thomas_muts,tumor_biospecimen_id %in% thomas_bls) %>% 
  group_by(Hugo_Symbol,tumor_biospecimen_id) %>% slice_head()
thomas_bygene = ungroup(thomas_muts_collapsed) %>% group_by(Hugo_Symbol) %>% tally() %>% mutate(frequency_BL_Thomas=round(100*n/236,1)) %>% rename("n_BL_Thomas"="n")

gene_df_full = left_join(gene_df_full,thomas_bygene,by=c("Gene"="Hugo_Symbol")) %>%
  mutate(n_BL_Thomas=ifelse(is.na(n_BL_Thomas),0,n_BL_Thomas)) %>%
  mutate(frequency_BL_Thomas=ifelse(is.na(frequency_BL_Thomas),0,frequency_BL_Thomas))

panea_muts_collapsed = 
  group_by(panea_muts,Hugo_Symbol,Tumor_Sample_Barcode) %>% slice_head()

panea_bygene = ungroup(panea_muts_collapsed) %>% group_by(Hugo_Symbol) %>% tally() %>% 
  mutate(frequency_BL_Panea=round(100*n/101,1)) %>% rename("n_BL_Panea"="n")

panea_reported_collapsed = filter(panea_reported_muts,Variant_Classification %in% c("Frame_Shift_Del","Frame_Shift_Ins","In_Frame_Del","In_Frame_Ins","Missense_Mutation","Nonsense_Mutation","Nonstop_Mutation","Splice_Region","Splice_Site","Translation_Start_Site")) %>%
  group_by(Hugo_Symbol,Tumor_Sample_Barcode) %>% slice_head()

panea_rep_bygene = ungroup(panea_reported_collapsed) %>% group_by(Hugo_Symbol) %>% tally() %>% 
  mutate(frequency_BL_Panea_original=round(100*n/101,1)) %>% rename("n_BL_Panea_original"="n")

gene_df_fuller = left_join(gene_df_full,panea_bygene,by=c("Gene"="Hugo_Symbol")) %>%
  mutate(Thomas_entity=ifelse(is.na(Thomas_entity),"NA",Thomas_entity))

gene_df_complete = left_join(gene_df_fuller,panea_rep_bygene,by=c("Gene"="Hugo_Symbol"))




