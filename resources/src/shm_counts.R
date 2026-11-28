library(GAMBLR)
ashm_df = read_tsv("~/git/LLMPP/resources/curated/somatic_hypermutation_locations_GRCh37.txt")

head(ashm_df)
ashm_df = mutate(ashm_df,name = paste(gene,region,sep="_"))
igll5_details = dplyr::filter(ashm_df,gene=="IGLL5")

igll5_all = get_ssm_by_region(chromosome=igll5_details$chr_name,qstart=igll5_details$hg19_start,qend=igll5_details$hg19_end,
                              streamlined = F)
all_meta = get_gambl_metadata()
collated_meta = collate_results(seq_type_filter = "genome") %>% select(sample_id,genetic_subgroup)
all_meta = left_join(all_meta,collated_meta)

capture_meta = get_gambl_metadata(seq_type_filter="capture") %>% 
  dplyr::filter(cohort %in% c("dlbcl_reddy","dlbcl_schmitz","dlbcl_chapuy"))

bl_all_meta = dplyr::filter(all_meta,pathology=="BL")

dlbcl_all_meta = dplyr::filter(all_meta,pathology=="DLBCL",!cohort %in% c("DLBCL_LSARP_Trios","tFL_LSARP_Trios"))

genome_coding = get_coding_ssm(seq_type="genome") %>% dplyr::filter(Variant_Classification!="Silent")


cll_all_meta = dplyr::filter(all_meta,pathology=="CLL")

bl_all_cases = select(bl_all_meta,Tumor_Sample_Barcode,cohort)
dlbcl_all_cases = select(dlbcl_all_meta,Tumor_Sample_Barcode,cohort)
cll_all_cases = select(cll_all_meta,Tumor_Sample_Barcode,cohort)

dlbcl_coding = dplyr::filter(genome_coding,Tumor_Sample_Barcode %in% dlbcl_all_cases$Tumor_Sample_Barcode)

maf_to_custom_track(dlbcl_coding,
                    dlbcl_all_meta,output_file = "~/git/LLMPP/hubs/ashm/ashm_hg19_DLBCL_coding.bb",
                    as_biglolly = T)


ashm_counts_all = get_ashm_count_matrix(regions_bed = ashm_df,
                                    these_samples_metadata =  dlbcl_all_meta)

ashm_counts_cll = get_ashm_count_matrix(regions_bed = ashm_df,
                                        these_samples_metadata =  cll_all_meta)


ashm_counts_bl = get_ashm_count_matrix(regions_bed = ashm_df,
                                        these_samples_metadata =  bl_all_meta)

all_ssm_region_maf = get_ssm_by_regions(regions_bed=ashm_df,basic_columns = T,streamlined = F,use_name_column = T)
capture_ssm_region_maf = get_ssm_by_regions(regions_bed=ashm_df,basic_columns = T,streamlined = F,use_name_column = T,seq_type="capture")


ashm_cll = dplyr::filter(all_ssm_region_maf,Tumor_Sample_Barcode %in% cll_all_meta$Tumor_Sample_Barcode)

maf_to_custom_track(ashm_cll,
                    cll_all_meta,output_file = "~/git/LLMPP/hubs/ashm/ashm_hg19_CLL.bb",as_bigbed = T,padding_size = 2)
ashm_bl = dplyr::filter(all_ssm_region_maf,Tumor_Sample_Barcode %in% bl_all_meta$Tumor_Sample_Barcode)

maf_to_custom_track(ashm_bl,
                    bl_all_meta,output_file = "~/git/LLMPP/hubs/ashm/ashm_hg19_BL.bb",as_bigbed = T,colour_column = "genetic_subgroup",
                    padding_size = 2)

ashm_dlbcl = dplyr::filter(all_ssm_region_maf,Tumor_Sample_Barcode %in% dlbcl_all_meta$Tumor_Sample_Barcode)

maf_to_custom_track(ashm_dlbcl,
                    dlbcl_all_meta,output_file = "~/git/LLMPP/hubs/ashm/ashm_hg19_DLBCL.bb",as_bigbed = T,padding_size = 2)


maf_to_custom_track(capture_ssm_region_maf,
                    capture_meta,output_file = "~/git/LLMPP/hubs/ashm/ashm_hg19_DLBCL_exomes.bb",as_bigbed = T)

capture_ssm_region_maf_anno = left_join(capture_ssm_region_maf,dplyr::select(capture_meta,cohort,Tumor_Sample_Barcode))

reddy_ashm = dplyr::filter(capture_ssm_region_maf_anno,cohort %in% c("dlbcl_reddy"))
maf_to_custom_track(reddy_ashm,
                    capture_meta,output_file = "~/git/LLMPP/hubs/ashm/ashm_hg19_DLBCL_exomes_reddy.bb",as_bigbed = T)

schmitz_ashm = dplyr::filter(capture_ssm_region_maf_anno,cohort %in% c("dlbcl_schmitz"))
maf_to_custom_track(schmitz_ashm,
                    capture_meta,output_file = "~/git/LLMPP/hubs/ashm/ashm_hg19_DLBCL_exomes_schmitz.bb",as_bigbed = T)

chapuy_ashm = dplyr::filter(capture_ssm_region_maf_anno,cohort %in% c("dlbcl_chapuy"))
maf_to_custom_track(chapuy_ashm,
                    capture_meta,output_file = "~/git/LLMPP/hubs/ashm/ashm_hg19_DLBCL_exomes_chapuy.bb",as_bigbed = T)



ashm_counts_binary = ashm_counts_all
ashm_counts_binary[ashm_counts_all>0]=1

ashm_counts_binary_cll = ashm_counts_cll
ashm_counts_binary_cll[ashm_counts_cll>0]=1

ashm_counts_binary_bl = ashm_counts_bl
ashm_counts_binary_bl[ashm_counts_bl>0]=1

cs = colSums(ashm_counts_binary)
cs_cll = colSums(ashm_counts_binary_cll)
cs_bl = colSums(ashm_counts_binary_bl)
dim(ashm_counts_binary)

ashm_rates = data.frame(region_name=names(cs),DLBCL_mut=unname(cs),CLL_mut=unname(cs_cll),BL_mut=unname(cs_bl)) %>% 
  mutate(total_DLBCL=304,total_CLL=179,total_BL=259) %>%
  mutate(pc_DLBCL=round(100*DLBCL_mut/total_DLBCL,2)) %>%
  mutate(pc_CLL=round(100*CLL_mut/total_CLL,2)) %>%
  mutate(pc_BL=round(100*BL_mut/total_BL,2)) 

ashm_details = left_join(ashm_df,ashm_rates) %>% 
  arrange(desc(pc_DLBCL)) %>% select(-region_name,-region) %>%
  select(name,chr_name,	hg19_start,	hg19_end,pc_DLBCL,	pc_CLL,pc_BL,DLBCL_mut,	CLL_mut,	BL_mut,total_DLBCL,	total_CLL,	total_BL)


write_tsv(ashm_details,file="~/git/LLMPP/resources/curated/somatic_hypermutation_locations_with_DLBCL_frequencies.tsv")
