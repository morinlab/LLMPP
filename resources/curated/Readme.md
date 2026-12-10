# Curated lymphoma gene lists

# What these files are and what they are not

These lists are meant to be comprehensive lists of genes that are (reportedly) enriched for non-silent or other driver mutations in one or more B-cell lymphomas. As a result, contain many genes that are likely not relevant to these malignancies and some genes may be missing if they are only affected by aberrant somatic hypermutation (aSHM) but not demonstrated to be _bona fide_ drivers. Comprehensive lists of regions affected by aSHM are provided separately but are not considered gene lists per-se because they are not all within genes. The completeness of these lists is a blessing and a curse. Be sure to filter the lists based on how stringent you would like to be. Most people will be interested in just the core lists.

## The lists

### DLBCL, FL and BL combined list

|Gene|DLBCL Tier|FL Tier|BL Tier|
|:-:|:-:|:-:|:-:|
|ARID1A|1|1|1|
|BCL6|1|1|1|
|BCL7A|1|1|1|
|CCND3|1|1|1|
|CREBBP|1|1|1|
|EZH2|1|1|3|
|FOXO1|1|1|1|
|GNA13|1|1|1|
|GNAI2|1|1|1|
|HIST1H1E|1|1|1|
|IGLL5|1|1|1|
|KMT2D|1|1|1|
|MYC|1|1|1|
|SMARCA4|1|1|1|
|TP53|1|1|1|
|B2M|1|1|2|
|BCL2|1|1|2|
|CARD11|1|1|2|
|CD83|1|1|2|
|EBF1|1|1|2|
|HIST1H1B|1|1|2|
|IRF8|1|1|2|
|PIM1|1|1|2|
|TBL1XR1|1|1|2|
|TNFRSF14|1|1|2|
|HIST1H1C|1|1|3|
|HIST1H2AM|1|1|3|
|ACTB|1|1||
|BCL10|1|1||
|BTK|1|1||
|EEF1A1|1|1||
|EP300|1|1||
|FAS|1|1||
|HIST1H1D|1|1||
|HIST1H2AC|1|1||
|HIST1H2BC|1|1||
|HVCN1|1|1||
|KLHL6|1|1||
|MEF2B|1|1||
|POU2AF1|1|1||
|POU2F2|1|1||
|RRAGC|1|1||
|SGK1|1|1||
|SOCS1|1|1||
|STAT6|1|1||
|TMSB4X|1|1||
|TNFAIP3|1|1||
|DDX3X|1|2|1|
|P2RY8|1|2|1|
|RHOA|1|2|1|
|BTG1|1|2|2|
|CXCR4|1|2|2|
|S1PR2|1|2|2|
|BTG2|1|2|3|
|CD79B|1|2|3|
|ACTG1|1|2||
|CD70|1|2||
|DUSP2|1|2||
|IRF4|1|2||
|ITPKB|1|2||
|KLF2|1|2||
|LTB|1|2||
|MEF2C|1|2||
|MYD88|1|2||
|NFKBIA|1|2||
|TMEM30A|1|2||
|ZNF608|1|2||
|FBXO11|1||1|
|HNRNPU|1||1|
|PTEN|1||1|
|RFX7|1||1|
|SIN3A|1||1|
|CDKN2A|1||2|
|IKZF3|1||2|
|KMT2C|1||2|
|PRDM1|1||2|
|TET2|1||2|
|ZFP36L1|1||2|
|BRAF|1||3|
|DTX1|1||3|
|ETS1|1||3|
|HIST1H2BK|1||3|
|MTOR|1||3|
|NOTCH1|1||3|
|SF3B1|1||3|
|ATM|1|||
|BIRC6|1|||
|CD58|1|||
|CIITA|1|||
|ETV6|1|||
|FBXW7|1|||
|GRB2|1|||
|GRHPR|1|||
|HIST1H3B|1|||
|HIST2H2BE|1|||
|HLA-A|1|||
|HLA-B|1|||
|HLA-C|1|||
|HLA-DMB|1|||
|IL4R|1|||
|JUNB|1|||
|KLHL14|1|||
|KRAS|1|||
|LCOR|1|||
|LRRN3|1|||
|MGA|1|||
|MPEG1|1|||
|MS4A1|1|||
|NFKBIE|1|||
|NFKBIZ|1|||
|NOL9|1|||
|NOTCH2|1|||
|OSBPL10|1|||
|PIM2|1|||
|PTPN6|1|||
|RB1|1|||
|SETD1B|1|||
|SPEN|1|||
|STAT3|1|||
|TAF1|1|||
|TOX|1|||
|UBE2A|1|||
|WEE1|1|||
|XPO1|1|||
|ZC3H12A|1|||
|ZNF292|1|||
|HIST1H2AG|2|1|3|
|MAP2K1|2|1||
|ID3|2||1|
|TCL1A|2||1|
|USP7|2||1|
|WNK1|2||1|
|PHF6|3||1|
|ATP6AP1||1||
|ATP6V1B2||1||
|CTSS||1||
|HIST1H2BG||1||
|VMA21||1||
|BMP7|||1|
|CHD8|||1|
|PCBP1|||1|
|TCF3|||1|
|TFAP4|||1|

### DLBCL

The master curated gene list for DLBCL including all genes nominated by any exome/genome-wide study can be found in this directory in `dlbcl_genes.tsv` or [here](dlbcl_genes.tsv). Most of the columns in this file are self-explanatory. The second column (Tier) refers to our confidence in the gene. Each gene is assigned to one of three based on the extent of data supporting its role in that entity, with Tier 1 and Tier 2 respectively representing the high- and moderate-confidence genes. Genes of particularly low confidence can also be assigned to a third tier, though not all lists contain Tier 3 genes. The citekey and PMID columns respectively refer to the BibTex citekey and PubMed ID of the first study that nominated that gene as a significantly mutated gene in DLBCL. 
The core gene list at the time this document was prepared is shown below. _This may not match the actual file, depending on whether this document is kept up to date. Please refer to [this file](dlbcl_genes.tsv) rather than the table you see below._ 



|Gene|Tier|aSHM|QC|Mean variant quality|citekey|PMID|MutationEffect|Mutation-PMID|MutationEffect-citekey|LymphGen|
|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
|ACTB|1|TRUE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534||||TRUE
|ACTG1|1|TRUE|NA||fanComprehensiveCharacterizationDriver2020|32565964||||FALSE
|ARID1A|1|FALSE|NA||zhangGeneticHeterogeneityDiffuse2013|23292937|LOF|38458187|barisicARID1AOrchestratesSWI2024|TRUE
|ATM|1|FALSE|NA||reddyGeneticFunctionalDrivers2017|28985567|LOF|11756177|camachoATMGeneInactivation2002|FALSE
|B2M|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|22137796|challa-malladiCombinedGeneticInactivation2011|FALSE
|BCL10|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|GOF|35658124|xiaBCL10MutationsDefine2022|TRUE
|BCL2|1|TRUE|NA||tanakaFrequentIncidenceSomatic1992|1339299||||TRUE
|BCL6|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|12504096|masclePointMutationsBCL62003|TRUE
|BCL7A|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|32576963|balinas-gaviraFrequentMutationsAminoterminal2020|FALSE
|BIRC6|1|FALSE|NA||reddyGeneticFunctionalDrivers2017|28985567||||FALSE
|BRAF|1|FALSE|NA||tiacciBRAFMutationsHairycell2011|22343534|LOF|15035987|wanMechanismActivationRAFERK2004|FALSE
|BTG1|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|33021411|almasmoumFrequentLossBTG12021|TRUE
|BTG2|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119||||TRUE
|BTK|1|FALSE|NA||albuquerqueEnhancingKnowledgeDiscovery2017|28327945|LOF|33419778|huFollicularLymphomaassociatedBTK2021|FALSE
|CARD11|1|FALSE|NA||lenzOncogenicCARD11Mutations2008|18323416|GOF|18323416|lenzOncogenicCARD11Mutations2008|FALSE
|CCND3|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|GOF|22885699|schmitzBurkittLymphomaPathogenesis2012|FALSE
|CD58|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|22137796|challa-malladiCombinedGeneticInactivation2011|TRUE
|CD70|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|36471481|nieDualRoleCD702022|TRUE
|CD79B|1|FALSE|NA||davisChronicActiveBcellreceptor2010|20054396|GOF|20054396|davisChronicActiveBcellreceptor2010|TRUE
|CD83|1|TRUE|NA||morinMutationalStructuralAnalysis2013|23699601||||TRUE
|CDKN2A|1|FALSE|NA||morinMutationalStructuralAnalysis2013|23699601|LOF|19260062|kannengiesserFunctionalStructuralGenetic2009|TRUE
|CIITA|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|26549456|mottokGenomicAlterationsCIITA2015|TRUE
|CREBBP|1|FALSE|NA||pasqualucciInactivatingMutationsAcetyltransferase2011|21390126|LOF|21390126|pasqualucciInactivatingMutationsAcetyltransferase2011|TRUE
|CXCR4|1|TRUE|NA||khodabakhshiRecurrentTargetsAberrant2012|23131835|LOF|36089616|zmajkovicovaGenotypephenotypeCorrelationsWHIM2022|FALSE
|DDX3X|1|FALSE|NA||reddyGeneticFunctionalDrivers2017|28985567|LOF|34437837|gongSequentialInverseDysregulation2021|TRUE
|DTX1|1|TRUE|NA||zhangGeneticHeterogeneityDiffuse2013|23292937||||TRUE
|DUSP2|1|TRUE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534||||TRUE
|EBF1|1|TRUE|NA||bohleRoleEarlyBcell2013|23174882|LOF|28692033|ramirez-komoSpontaneousLossLineage2017|FALSE
|EEF1A1|1|FALSE|NA||chapuyMolecularSubtypesDiffuse2018|29713087||||FALSE
|EP300|1|FALSE|NA||pasqualucciInactivatingMutationsAcetyltransferase2011|21390126|LOF|21390126|pasqualucciInactivatingMutationsAcetyltransferase2011|TRUE
|ETS1|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119||||TRUE
|ETV6|1|TRUE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534|LOF|24997145|wangETV6MutationCohort2014|TRUE
|EZH2|1|FALSE|NA||morinSomaticMutationsAltering2010|20081860|GOF|21078963|sneeringerCoordinatedActivitiesWildtype2010|TRUE
|FAS|1|FALSE|NA||schollMutationsRegionFAS2007|17487740|LOF|20935634|wangFasFADDDeathDomain2010|FALSE
|FBXO11|1|FALSE|NA||arthurGenomewideDiscoverySomatic2018|30275490|LOF|22113614|duanFBXO11TargetsBCL62011|FALSE
|FBXW7|1|FALSE|NA||zhangGeneticHeterogeneityDiffuse2013|23292937|LOF|32350066|saffieFBXW7TriggersDegradation2020|FALSE
|FOXO1|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|GOF|23460611|trinhAnalysisFOXO1Mutations|FALSE
|GNA13|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|25274307|muppidiLossSignalingGa132014|FALSE
|GNAI2|1|FALSE|NA||morinMutationalStructuralAnalysis2013|23699601|GOF|25274307|muppidiLossSignalingGa132014|FALSE
|GRB2|1|FALSE|NA||pasqualucciAnalysisCodingGenome2011|21804550||||FALSE
|GRHPR|1|TRUE|NA||schmitzGeneticsPathogenesisDiffuse2018|29641966||||TRUE
|HIST1H1B|1|TRUE|NA||chapuyMolecularSubtypesDiffuse2018|29713087||||FALSE
|HIST1H1C|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119||||FALSE
|HIST1H1D|1|TRUE|NA||morinMutationalStructuralAnalysis2013|23699601||||FALSE
|HIST1H1E|1|TRUE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534||||FALSE
|HIST1H2AC|1|TRUE|NA||morinMutationalStructuralAnalysis2013|23699601||||FALSE
|HIST1H2AM|1|TRUE|NA||chapuyMolecularSubtypesDiffuse2018|29713087||||FALSE
|HIST1H2BC|1|TRUE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534||||FALSE
|HIST1H2BK|1|TRUE|NA||zhangGeneticHeterogeneityDiffuse2013|23292937||||FALSE
|HIST1H3B|1|TRUE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534||||FALSE
|HIST2H2BE|1|TRUE|NA||chapuyMolecularSubtypesDiffuse2018|29713087||||FALSE
|HLA-A|1|FALSE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534|LOF|34050029|fangazioGeneticMechanismsHLAI2021|TRUE
|HLA-B|1|FALSE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534|LOF|34050029|fangazioGeneticMechanismsHLAI2021|TRUE
|HLA-C|1|FALSE|NA||schmitzGeneticsPathogenesisDiffuse2018|29641966|LOF|34050029|fangazioGeneticMechanismsHLAI2021|FALSE
|HLA-DMB|1|FALSE|NA||schmitzGeneticsPathogenesisDiffuse2018|29641966||||FALSE
|HNRNPU|1|FALSE|NA||reddyGeneticFunctionalDrivers2017|28985567||||FALSE
|HVCN1|1|FALSE|NA||chapuyMolecularSubtypesDiffuse2018|29713087||||FALSE
|IKZF3|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|GOF|33689703|lazarianHotspotMutationTranscription2021|FALSE
|IL4R|1|TRUE|NA||dunsCharacterizationDLBCLPMBL2021|33684939|GOF|29467182|viganoSomaticIL4RMutations2018|FALSE
|IRF4|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119||||TRUE
|IRF8|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|38996030|qiuIRF8mutantCellLymphoma2024|TRUE
|ITPKB|1|TRUE|NA||schmitzGeneticsPathogenesisDiffuse2018|29641966|LOF|29650799|tiacciPervasiveMutationsJAKSTAT2018|TRUE
|JUNB|1|FALSE|PASS|3|lohrDiscoveryPrioritizationSomatic2012|22343534||||TRUE
|KLF2|1|TRUE|NA||pasqualucciAnalysisCodingGenome2011|21804550||||TRUE
|KLHL14|1|FALSE|NA||zhangGeneticHeterogeneityDiffuse2013|23292937|LOF|32127472|choiRegulationCellReceptordependent2020|TRUE
|KLHL6|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|29695787|choiLossKLHL6Promotes2018|FALSE
|KMT2C|1|FALSE|NA||zhangGeneticHeterogeneityDiffuse2013|23292937||||FALSE
|KMT2D|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|26366712|zhangDisruptionKMT2DPerturbs2015|TRUE
|KRAS|1|FALSE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534|GOF|9219684|scheffzekRasRasGAPComplexStructural1997|FALSE
|LRRN3|1|FALSE|NA||zhangGeneticHeterogeneityDiffuse2013|23292937||||FALSE
|LTB|1|TRUE|NA||chapuyMolecularSubtypesDiffuse2018|29713087||||FALSE
|MEF2B|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119|NEO|23974956; 26245647|ponMEF2BMutationsNonHodgkin2015|TRUE
|MEF2C|1|TRUE|NA||hubschmannMutationalMechanismsShaping2021|33953289||||FALSE
|MGA|1|FALSE|NA||reddyGeneticFunctionalDrivers2017|28985567|LOF|23039309|depaoliMGASuppressorMYC2013|FALSE
|MIR142|1|TRUE|NA||kwanhianMicroRNA142Mutated202012|23342264|LOF|29724719|trissalMIR142LossofFunctionMutations2018|FALSE
|MPEG1|1|FALSE|NA||morinMutationalStructuralAnalysis2013|23699601||||TRUE
|MS4A1|1|TRUE|NA||rushtonGeneticEvolutionaryPatterns2020|32589730|LOF|32589730|rushtonGeneticEvolutionaryPatterns2020|FALSE
|MTOR|1|FALSE|NA||zhangGeneticHeterogeneityDiffuse2013|23292937|GOF|24631838|grabinerDiverseArrayCancerassociated2014|FALSE
|MYC|1|TRUE|NA||pasqualucciHypermutationMultipleProtooncogenes2001|11460166|GOF|38565249|freieGermlinePointMutation2024|FALSE
|MYD88|1|FALSE|NA||ngoOncogenicallyActiveMYD882011|21179087|GOF|21179087|ngoOncogenicallyActiveMYD882011|TRUE
|NFKBIA|1|FALSE|NA||thomasMutationalAnalysisIkappaBalpha2004|15198731|LOF|10637284|jungnickelClonalDeleteriousMutations2000|TRUE
|NFKBIE|1|FALSE|NA||morinGeneticLandscapesRelapsed2016|26647218|LOF|25987724|mansouriFunctionalLossIkBe2015|FALSE
|NFKBIZ|1|TRUE|NA||morinGeneticLandscapesRelapsed2016|26647218|GOF|30275490|arthurGenomewideDiscoverySomatic2018|FALSE
|NOL9|1|FALSE|NA||schmitzGeneticsPathogenesisDiffuse2018|29641966||||TRUE
|NOTCH1|1|FALSE|NA||pasqualucciAnalysisCodingGenome2011|21804550|GOF|29045844|ryanCellRegulomeLinks2017|TRUE
|NOTCH2|1|FALSE|NA||zhangGeneticHeterogeneityDiffuse2013|23292937|GOF|19445024|leeGainoffunctionMutationsCopy2009|TRUE
|OSBPL10|1|TRUE|NA||zhangGeneticHeterogeneityDiffuse2013|23292937||||TRUE
|P2RY8|1|FALSE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534|LOF|25274307|muppidiLossSignalingGa132014|FALSE
|PIM1|1|TRUE|NA||pasqualucciHypermutationMultipleProtooncogenes2001|11460166|GOF|27904766|kuoRolePIM1Ibrutinibresistant2016|TRUE
|PIM2|1|TRUE|NA||reddyGeneticFunctionalDrivers2017|28985567||||TRUE
|POU2AF1|1|TRUE|NA||chapuyMolecularSubtypesDiffuse2018|29713087|LOF|30802265|gonzalez-rinconUnravelingTransformationFollicular2019|FALSE
|POU2F2|1|FALSE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534|LOF|26993806|hodsonRegulationNormalBcell2016|FALSE
|PRDM1|1|FALSE|NA||pasqualucciInactivationPRDM1BLIMP12006|NA|LOF|16492805|pasqualucciInactivationPRDM1BLIMP12006|TRUE
|PTEN|1|FALSE|NA||reddyGeneticFunctionalDrivers2017|28985567|LOF|23840064|pfeiferPTENLossDefines2013|FALSE
|PTPN6|1|FALSE|PASS|3|reddyGeneticFunctionalDrivers2017|28985567|LOF|26565811|demosthenousLossFunctionMutations2015|FALSE
|RB1|1|FALSE|NA||morinMutationalStructuralAnalysis2013|23699601|LOF|17332242|pinyolInactivationRB1Mantlecell2007|FALSE
|RFX7|1|FALSE|NA||arthurGenomewideDiscoverySomatic2018|30275490|LOF|30926791|weberPiggyBacTransposonTools2019|FALSE
|RHOA|1|FALSE|NA||zhangGeneticHeterogeneityDiffuse2013|23292937|LOF|26616858|ohayreInactivatingMutationsGNA132016|FALSE
|RRAGC|1|FALSE|NA||okosunRecurrentMTORC1activatingRRAGC2016|26691987|GOF|26691987|okosunRecurrentMTORC1activatingRRAGC2016|FALSE
|S1PR2|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|25274307|muppidiLossSignalingGa132014|TRUE
|SETD1B|1|FALSE|NA||albuquerqueEnhancingKnowledgeDiscovery2017|28327945|LOF|TBD||TRUE
|SF3B1|1|FALSE|NA||reddyGeneticFunctionalDrivers2017|28985567|NEO|23160465|cazzolaBiologicClinicalSignificance2013|FALSE
|SGK1|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119|GOF|33988691|gaoSGK1MutationsDLBCL2021|TRUE
|SIN3A|1|FALSE|NA||chapuyMolecularSubtypesDiffuse2018|29713087||||FALSE
|SMARCA4|1|FALSE|NA||reddyGeneticFunctionalDrivers2017|28985567|LOF|33144586|fernandoFunctionalCharacterizationSMARCA42020|FALSE
|SOCS1|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|15572583|melznerBiallelicMutationSOCS12005|TRUE
|SPEN|1|FALSE|NA||albuquerqueEnhancingKnowledgeDiscovery2017|28327945||||TRUE
|STAT3|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|GOF|23861822|huNovelMissenseM206K2013|TRUE
|STAT6|1|FALSE|NA||yildizActivatingSTAT6Mutations2015|25428220|GOF|35851155|mentzPARP14NovelTarget2022|TRUE
|TAF1|1|FALSE|NA||morinMutationalStructuralAnalysis2013|23699601||||FALSE
|TBL1XR1|1|FALSE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534|LOF|32619424|venturuttiTBL1XR1MutationsDrive2020|TRUE
|TET2|1|FALSE|NA||albuquerqueEnhancingKnowledgeDiscovery2017|28327945|LOF|23831920|asmarGenomewideProfilingIdentifies2013|TRUE
|TMEM30A|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|32094924|ennishiTMEM30ALossoffunctionMutations2020|TRUE
|TMSB4X|1|TRUE|NA||reddyGeneticFunctionalDrivers2017|28985567||||FALSE
|TNFAIP3|1|FALSE|NA||compagnoMutationsMultipleGenes2009|19412164|LOF|19412164|compagnoMutationsMultipleGenes2009|TRUE
|TNFRSF14|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|TBD||TRUE
|TOX|1|FALSE|NA||reddyGeneticFunctionalDrivers2017|28985567||||TRUE
|TP53|1|FALSE|NA||morinFrequentMutationHistonemodifying2011|21796119|LOF|12826609|katoUnderstandingFunctionstructureFunctionmutation2003|TRUE
|UBE2A|1|FALSE|NA||lohrDiscoveryPrioritizationSomatic2012|22343534||||TRUE
|WEE1|1|FALSE|NA||schmitzGeneticsPathogenesisDiffuse2018|29641966||||TRUE
|XPO1|1|FALSE|NA||mareschalWholeExomeSequencing2016|26608593|NEO|33007990|miloudiXPO1E571KMutationModifies2020|FALSE
|ZC3H12A|1|FALSE|NA||chapuyMolecularSubtypesDiffuse2018|29713087|LOF|19747262|skalniakRegulatoryFeedbackLoop2009|FALSE
|ZFP36L1|1|TRUE|NA||morinFrequentMutationHistonemodifying2011|21796119||||TRUE
|ZNF292|1|FALSE|NA||reddyGeneticFunctionalDrivers2017|28985567||||FALSE
|ZNF608|1|FALSE|NA||morinMutationalStructuralAnalysis2013|23699601||||FALSE
|LCOR|1|FALSE|NA||novakWholeexomeAnalysisReveals2015|26314988||||FALSE

### Burkitt lymphoma

The master curated list for BL including DLBCL genes that have been scrutinized within BL is can be found in `bl_genes.tsv` (or [here](bl_genes.tsv)). As in the cHL list, Tier 3 can also hold, case by case, a gene whose reported BL mutations more likely reflect other diagnoses or variants of unknown significance, with the reason in `Notes` (EZH2, December 2026: its Y641 mutations mark DLBCL/HGBCL; see `gene_evidence.tsv`).

### Follicular lymphoma

The master curated list for FL including DLBCL genes that have been scrutinized within BL is can be found in `fl_genes.tsv` (or [here](fl_genes.tsv)).

### Primary mediastinal large B-cell lymphoma and classic Hodgkin lymphoma

`pmbl_genes.tsv` (PMBCL) and `chl_genes.tsv` (cHL) were one mediastinal list until December 2026; they are now separate, and each gene's evidence must come from its own entity.

- **PMBCL** (`pmbl_genes.tsv`): only studies of PMBCL patient tumours (or PMBCL ctDNA) count. `citekey`/`earliest_description` is the first study presenting the gene as recurrently mutated in PMBCL, and `Additional_Support` the first later study from another group (or a study with functional data on the mutations) that makes it Tier 1. Gray-zone lymphoma (Sarkozy 2021) and DLBCL with a PMBL-like expression signature (Duns 2021) are not PMBCL evidence. `PMBL_De_Leval` marks genes in the de Leval 2022 review (not a study; never an origin or a confirmer).
- **cHL** (`chl_genes.tsv`): reviewed December 2026 against cHL studies of tumour tissue (microdissected or flow-sorted HRS cells, whole tumour) and cHL ctDNA. `citekey`/`earliest_description` is the first study presenting the gene as recurrently mutated in cHL, and `Additional_Support` the first later study from another group (or functional data on the mutations) that makes it Tier 1. Genes appearing only in a threshold figure and never discussed don't count, nor do heatmaps showing every gene of a small panel. The Küppers labs count as one group, as do the Weill Cornell groups. aSHM targets (e.g. IGLL5) are held at Tier 2, with no functional direction unless one is already known. `CHL_De_Leval` marks genes in the de Leval 2022 review (not a study; never an origin or a confirmer). Tier 3 also holds, case by case, genes whose reported variants are mostly of unknown significance (e.g. missense mutations where the known driver mechanism is truncation), with the reason in `Notes` (NOTCH2, December 2026). Such genes are kept at Tier 3 rather than dropped, so the same evidence isn't used to add them again.

### Plasmablastic lymphoma

`pbl_genes.tsv` (PBL) was started in December 2026 from the PBL sequencing studies of patient tumours (Garcia-Reyero 2021, Liu 2020, Leeman-Neill 2022, Ramis-Zaldivar 2021, Frontzek 2021, Witte 2022, Chen 2024, Pomares 2025; Montes-Moreno 2017 for PRDM1). Columns follow the cHL list: `citekey`/`earliest_description` is the first study presenting the gene as recurrently mutated in PBL, and `Additional_Support` the first later study from another group that makes it Tier 1. The same rules as for cHL apply: threshold figures and full-panel heatmaps don't count on their own, and aSHM targets (SOCS1, PIM1, SGK1, KLHL6, DTX1, MYC) are held at Tier 2. The Santander studies (Montes-Moreno 2017, Garcia-Reyero 2021, Pomares 2025) count as one group; Liu 2020 and Leeman-Neill 2022 (both Columbia, no shared authors) count as two. Left off: PRDM1 (its reported variants are SNPs or single cases; its role in PBL is deletion), genes Liu 2020 names only in a "1–5%" summary sentence, Frontzek 2021's repeat-region or unvalidated significant genes (e.g. ATN1, ATXN3), Witte 2022's significant genes outside its text (its MutSigCV figure isn't q-filtered; HNRNPUL2 and LNP1 are identical recurrent indels) and Pomares 2025's low-allele-fraction, tumour-only genes (e.g. PABPC1, PRRC2C). Chen 2024 was read from its abstract only.

### Further evidence for listed genes

Each gene list records two studies per gene: the first report (`citekey`) and, for Tier 1, the first independent confirmation (`Additional_Support`). [`gene_evidence.tsv`](gene_evidence.tsv) records any other study bearing on a listed gene, one row per gene, entity, study and role. It was started in December 2026 so that further reports, and doubts about the studies already cited, have a place other than `Notes`.

| Column | Meaning |
|:--|:--|
| `gene` | HGNC symbol; must be on the entity's gene list (any tier). |
| `entity` | `DLBCL`, `FL`, `BL`, `MCL`, `MZL`, `PMBCL`, `cHL` or `PBL`. |
| `citekey`, `pmid` | The study; `citekey` must have a row in `misc/citations_details.tsv`. `pmid` may be left blank and is then taken from there. |
| `role` | `supporting`: a further report of recurrent coding mutation in the entity, beyond the first report and confirmation. `functional`: functional data on the mutations in an appropriate model. `contested`: a study (often the first report or the confirmation itself) whose evidence for this gene is doubtful; say why in `note`. `against`: a study that looked for mutations in the gene in this entity and found them absent or rare, or presented them as a feature of another entity. |
| `evidence` | `genome`, `exome`, `panel`, `ctDNA`, `functional` or `other` (e.g. RNA-seq). |
| `note` | What the study shows for the gene, or why it is contested. |

A `supporting` row uses the same bar as a confirmation (the gene is presented as a finding, not only in a threshold figure or a full-panel heatmap). This file doesn't change tiers: a tier still follows from `citekey` and `Additional_Support` under the rules above, and a tier change made because of a `contested` row is recorded in the list's `Notes` as well.

A doubt about a whole study, rather than about one gene, goes in the `caveat` column of `misc/citations_details.tsv` (e.g. Burkhardt 2022: suspected inclusion of BCL2-translocated double-hit cases among its adult BLs). A caveat is documentation only: it doesn't stop the study serving as a first report or confirmation. Studies a caveat relies on are cited as `[@citekey]` and need their own row in `citations_details.tsv`.

Citekeys throughout these files (gene lists, `gene_evidence.tsv`, `citations_details.tsv`, caveats, copy-number, rearrangement and pathway tables) are those of the maintained bibliography in the Lymphopedia site repository (`morinlab.bib`, plus `extra_references.bib` for references not yet in the Zotero export). `morinlab.bib` in this repository is a link to that file. The reference database build warns about any citekey missing from it. When a gene that rests on such a study is reviewed, the finding goes in `gene_evidence.tsv`.

### aSHM regions

The curated aSHM regions are in `aSHM/somatic_hypermutation_locations_GRCh37.txt` and `aSHM/somatic_hypermutation_locations_hg38.txt` (one row per region: chromosome, start, end, gene, region name, regulatory comment). These two files are the single source of the catalogue: the Lymphopedia reference database, GAMBLR.chat and the GAMBLR.data package (its `somatic_hypermutation_locations` and `*_ashm_regions` objects) are all built from them, so changes are made here and nowhere else. `aSHM/somatic_hypermutation_locations_GRCh37.bed` is the same GRCh37 regions in BED format, regenerated from the txt file whenever it changes. _Contributors willing to help fill in regions you think need to be added to this list are encouraged to submit a GitHub issue and we'll review the data we have to determine if this is warranted._

Gene names follow the symbols used in GAMBL's MAF files, which can differ from current HGNC symbols (e.g. KIAA0226L, now RUBCNL), so regions match the mutations annotated to them.

`aSHM/somatic_hypermutation_locations_with_DLBCL_frequencies_*.tsv` are an older snapshot (the number and percentage of DLBCL, FL, CLL and BL genomes mutated in each region, from `scripts/count_ashm_freq.R`) and don't track later changes to the catalogue; current frequencies are on Lymphopedia's aSHM pages.

### Published outcome associations

[`outcome_associations.tsv`](outcome_associations.tsv) lists published associations between mutation of a single
gene and patient outcome, one row per claim. It also takes copy-number claims for genes curated as copy-number drivers
in that entity and direction ([`cn_drivers.tsv`](cn_drivers.tsv)), e.g. BCL2 gain or TP53 loss in DLBCL, with `features`
naming the event ("BCL2 gain", "FCGR2B high-level gain"), and rearrangement claims ("MYC rearrangement", a double hit
as "MYC rearrangement;BCL2 rearrangement" with `combine` `all`, listed under each gene). Lymphopedia tests each claim it can in the GAMBL patients with
published outcome data and shows the result on the gene's page. Associations of genetic subtypes or signatures that a gene is
part of (e.g. MCD, BN2, ST2) are not listed here.

| Column | Meaning |
|:--|:--|
| `gene`, `entity` | the gene and the lymphoma the claim is about |
| `features` | the alteration, in GAMBLR.chat feature syntax: a gene (any non-silent coding mutation), a gene and protein change (`MYD88 L265P`) a gene's copy-number change (`CDKN2A loss`, `MYC gain`) or rearrangement (`MYC rearrangement`, `MYC rearrangement IG`; `BCL2 rearrangement or BCL6 rearrangement` for either; `excluding BCL2 rearrangement` to leave those patients out); several separated by `;`. Empty when the published definition can't be tested this way (a mutation subtype, a treatment interaction) |
| `combine` | with several features: `all` (patients with all of them) or `any` |
| `filter` | the published population as `grouping=value` (e.g. `COO_consensus=ABC`, `cohort=BL_Pediatric`), several values separated by `,`, or `grouping!=value` for everyone but those values (e.g. `site_country!=Uganda,Brazil`, where a paper excluded patients by treatment site); several filters separated by `;`; empty for all patients. A grouping GAMBL's data don't have (e.g. `stage=limited`) still records the published population; Lymphopedia lists the claim as not testable |
| `endpoint` | `OS` or `PFS`, the closest GAMBL endpoint to the published one; anything else (e.g. `transformation`) isn't tested |
| `direction` | the published direction for mutated patients: `worse`, `better`, `none` (a published null result, kept as a record; Lymphopedia doesn't test these, since a non-significant result is no evidence of no effect) or `unstated` |
| `adjusted_for` | covariates the claim was independent of: `IPI` and/or `LymphGen`, separated by `;` |
| `source_cohorts` | GAMBL studies that contain the publication's own patients. The claim is tested on them (reproduction) and, separately, on the other patients (validation), so the independent test never uses the patients that produced the claim |
| `finding` | the published result, in a sentence |
| `population_note` | the published population or endpoint, where it differs from what GAMBL can match |
| `citekey`, `pmid` | the publication |
| `reproduction_features` | optional: the alteration for the reproduction, when it can't be the published one on the publication's own patients (e.g. mutations only, where GAMBL has no copy number for them); empty to use `features` |
| `contrast` | optional, for several features combined with `all`: `none` to compare patients with all of them with patients with none (each other combination its own group, as in a model with one group per genotype); empty to compare them with everyone else |
| `published_n` | optional: the number of patients in the publication's analysis, shown beside the reproduction's |
| `supported_by` | optional: PMIDs (`;`-separated) of later papers reporting the same claim, shown as "also reported in". One row per distinct claim (gene, entity, definition, population, endpoint, direction); a paper that repeats a claim goes here rather than getting its own row |

[`outcome_associations_other.tsv`](outcome_associations_other.tsv) records published outcome associations that don't
fit a gene page yet, so they can be revisited: copy-number gains or losses of genes
that aren't curated copy-number drivers in that entity (those of curated drivers go in the main table), regions and arms, subtypes and signatures, gene expression levels, and genes without a page. It has the columns
above (`gene` is the gene a claim is about, if any) plus `alteration` (e.g. "BCL2 rearrangement"), `alteration_type`
(rearrangement, gain, loss, region, subtype, expression or mutation), `why_not_on_site` and `testable_now` (whether, and how, GAMBL's
data could test it). Lymphopedia doesn't read it. Claims about a mutation together with a deletion of the same gene stay
in the main table.

### Copy-number drivers

[`cn_drivers.tsv`](cn_drivers.tsv) lists genes curated as drivers through copy-number change: amplification, gain or deletion rather than coding mutation. It's separate from the per-entity gene lists, which only take genes nominated by coding mutation (Coyle et al. 2025). A gene can be in both. CD274, for example, is a tier 1 DLBCL gene by mutation and also a DLBCL copy-number driver by amplification. Each row is one gene, entity and copy-number event.

| Column | Meaning |
|:--|:--|
| `gene` | HGNC symbol. Empty for an event recorded only as a region, because no gene in it is attributed yet. |
| `entity` | DLBCL, FL, BL, PMBCL, MCL, MZL, …, with PMBCL covering the mediastinal spectrum (cHL and gray-zone copy-number evidence count under PMBCL; the gene lists are now separate, see above), and transformations tracked separately where the evidence is specific to them: `tFL` (transformed FL), `Richter` (Richter transformation of CLL). |
| `region` | Cytoband of the recurrent event, e.g. `9p24.1`. |
| `direction` | `gain` or `loss`. |
| `cn_level` | The level that counts: `amplification` or `gain` for gains, `deep_loss` (homozygous deletion) or `loss` for losses. Use the level the evidence supports. For example, only amplification raises PD-L1 in DLBCL, so 9p24.1 is recorded as `amplification`. |
| `tier` | `1` (high confidence) or `2` (nominated, not yet confirmed). |
| `citekey`, `pmid` | The nominating study: the first to report a significant recurrent focal event in the entity that contains the gene. |
| `confirmed_by_pmid` | Independent studies that reproduce the event over the gene in the entity, separated by `;`. |
| `attribution` | Why the gene, rather than its neighbours in the region, is the target. A `;`-separated list of `type:pmid,pmid`, where `type` is one of: `sole_gene` (the only gene in the minimal region or recurrent high-level event), `cis_expression` (its expression or protein level tracks its copy number in primary tumours), `structural_variant` or `mutation` (role-concordant alterations of the same gene in the entity), or `functional` (experimental evidence for the altered gene). |
| `notes` | Caveats, and the evidence behind decisions. |

Rules:
- **Region-only rows** (`gene` empty) record recurrent events whose target isn't attributed; `tier` 1 then means the region was reproduced by an independent study.
- **Tier 2 (nomination):** a study reports a significant recurrent focal event in the entity (e.g. GISTIC q < 0.1, at least 3% of tumours) that contains the gene, in a direction that fits a known or plausible role.
  - Without a significance test, a focal event seen in more than one tumour of a published cohort of the entity can also be nominated when functional evidence (below) shows that the dosage change is relevant, as for PVT1 promoter deletions in DLBCL.
- **Naming a gene:** at least one `attribution` type is needed. Otherwise the event is recorded as a region (`gene` empty).
  - Expression alone (`cis_expression` with no other type) is enough when a nominating or confirming study itself names the gene as the target of the event. When the gene is our pick from a study's list of genes whose expression tracks copy number, it is named only if it is the only, or clearly the strongest, such gene in the minimal region and is also a mutation driver in the same entity (any tier). Otherwise the row is a region and the candidate is given in `notes`.
- **Arm-level events** are never attributed to a gene.
- **Tier 1:** the gene has attribution evidence and either:
  - the event over the gene is reproduced in the entity by a study from a different group and cohort; or
  - functional evidence shows that changing the gene's dosage in the direction of the event drives a relevant phenotype in an appropriate model, as functional data on the mutations do for the gene lists (Coyle et al. 2025). For a gain: over-expression in B cells or lymphoma cells, or knockdown that is toxic in cell lines carrying the gain. For a loss: knockdown, knockout or silencing of the deleted element. Showing that cell lines depend on the gene, without linking that to its copy number, doesn't count; nor do pooled CRISPR screens. Such rows have `functional` attribution and may leave `confirmed_by_pmid` empty.
  - For reproduction:
    - Gene-specific FISH or qPCR can confirm.
    - A study doesn't count as self-confirmation just because one author also wrote the nominating paper.
    - The nominating group, the same cohort reanalysed, and the high false-positive sources (Duke: Zhang 2013, Reddy 2017; Fan 2020) can't confirm. Partly overlapping cohorts from different groups can (DLBclass and Chapuy 2018 confirm Scholtysik 2015 despite shared German trial cases).
- **Evidence:** only published literature counts, never GAMBL's own calls.
- **Curator rulings** can hold a row at tier 2 when the evidence conflicts, as for MYC gain in DLBCL; the notes say why.

[`misc/cn_peak_review.tsv`](misc/cn_peak_review.tsv) tracks which significant copy-number peaks have been reviewed, so curation works through a defined list. One row per DLBclass 2025 GISTIC peak with q < 0.1 (DLBCL; most are Chapuy 2018's peaks, reused by DLBclass with the same boundaries and q values, so a row's nominating or confirming study is Chapuy 2018 when the peak is Chapuy's), plus candidates from elsewhere: its `status` is `curated` (rows in `cn_drivers.tsv`, listed in `cn_drivers`), `in_review`, `to_review` or `rejected` (reason in `notes`). Other entities get rows as their peak tables are added.

### Driver rearrangements

[`sv_drivers.tsv`](sv_drivers.tsv) lists the established translocations and fusions that activate a driver gene, one row per gene and entity. It completes the per-gene driver tables on Lymphopedia; it isn't tiered and doesn't track confirming studies.

| Column | Meaning |
|:--|:--|
| `gene` | HGNC symbol of the gene activated or fused. |
| `entity` | As in `cn_drivers.tsv`. |
| `event` | The rearrangement, e.g. `t(14;18)`. |
| `partners` | `;`-separated partners: IG loci (`IGH`, `IGK`, `IGL`), partner genes, or `non-IG` for varied non-immunoglobulin partners. |
| `citekey`, `pmid` | Discovery: the first paper to clone the rearrangement and name the gene, in any entity (`;`-separated when two groups published together). |
| `notes` | Caveats. |

Only published literature counts, never GAMBL's own calls.

### Pathways

[`pathways.tsv`](pathways.tsv) assigns genes to pathways and, within each pathway, to modules (e.g. the PRC2 complex within histone modification), for pathway figures on Lymphopedia. One row per gene and pathway; a gene can be in several pathways.

| Column | Meaning |
|:--|:--|
| `pathway` | Pathway name as displayed, e.g. `Histone modification`. |
| `slug` | Short identifier, e.g. `histone-modification`. |
| `module` | The gene's complex or activity within the pathway, e.g. `H3K27 methylation (PRC2)`. Modules are drawn in order of first appearance. |
| `position` | Order of the gene within the pathway. |
| `gene` | Symbol as used in the gene lists. |
| `protein` | Optional: the protein's common name where it differs from the symbol (e.g. `p50` for NFKB1, `A20` for TNFAIP3), shown beside the symbol in pathway figures. The same in every row of a gene. |
| `citekey`, `pmid` | Optional: a study establishing the gene's function in the module, where it isn't textbook biochemistry. |
| `notes` | Caveats, e.g. a gene with a second activity. |

Rules:
- **Membership is by function**, not by how often the gene is mutated or its tier. Whether a gene is counted in an entity, and which of its alterations count, comes from the gene lists and the copy-number and rearrangement driver tables, not from this file.
- **Any gene with a cited role in the pathway can be a member**, whatever its tier (e.g. SYK in BCR signalling). Figures apply their own rules (tier, whether the gene is loaded) when they are built.
- **Roles (loss or gain of function) aren't recorded here.** They come from the curated mutation effect and the driver tables.

### Pathway references

[`pathway_references.tsv`](pathway_references.tsv) records the reviews a pathway's membership follows as a whole, so the members that are textbook biochemistry (no `citekey` in `pathways.tsv`) have a source. One row per pathway and review; a pathway can have several (e.g. one for its canonical and one for its non-canonical branch).

| Column | Meaning |
|:--|:--|
| `slug` | The pathway, as in `pathways.tsv`. |
| `scope` | What part of the pathway the review covers, e.g. `non-canonical NF-κB signalling`. |
| `citekey`, `pmid` | The review. |
| `notes` | Optional caveats. |

Rules:
- **Reviews, not books** (journal reviews or perspectives only, never books or chapters).
- **Gene-specific sources stay in `pathways.tsv`.** A member whose place in the pathway isn't covered by these reviews needs its own `citekey`.

### Pathway edges

[`pathway_edges.tsv`](pathway_edges.tsv) records directed relationships between members of a pathway, for drawing pathway maps. One row per relationship; a gene pair can have several rows (e.g. a feedback loop, or two mechanisms). Pathways can have members without any edges.

| Column | Meaning |
|:--|:--|
| `edge_id` | Stable identifier, `<slug>_e<n>`, for later tables that refer to edges. |
| `pathway` | Pathway name, as in `pathways.tsv`. |
| `source`, `target` | Gene symbols. Usually both are members of the pathway in `pathways.tsv`; an endpoint that isn't is a **context node** (e.g. CARD11 as BCR signalling's exit to NF-kB): drawn for orientation, never counted in the pathway. |
| `effect` | What the source does to the target: `activates`, `inhibits`, or `binds` (interaction with no known sign). |
| `mechanism` | How: e.g. `transcriptional`, `sequestration`, `phosphorylation`, `ubiquitination`. |
| `context_entities` | Entities in which the relationship was shown (e.g. `BL`); empty if general. Provenance only: it does not restrict where genes are counted. |
| `evidence` | Kind of evidence: e.g. `cell line`, `primary tumour`, `mouse`, `biochemistry`. |
| `citekey`, `pmid` | The study establishing the relationship. |
| `notes` | Details, and mutations shown to change the edge, written as `Abolished by: ...; escaped by: ...; enhanced by: ...`. |

## How to contribute

These lists may be incomplete and may contain errors. If you believe a gene is missing, is mis-attributed, etc please let us know. _Contributors willing to help fill in missing data (genes, citations, hot spots) are encouraged to submit a GitHub issue._ 

## How to cite

If you use the information in these lists please cite the following papers:

### DLBCL gene list

Minimum Information for Reporting a Genomics Experiment. Dreval K, Boutros PC, Morin RD.
Blood. 2022 Oct 11:blood.2022016095. doi: 10.1182/blood.2022016095. PMID: 36219881

### BL gene list

GENETIC SUBGROUPS INFORM ON PATHOBIOLOGY IN ADULT AND PEDIATRIC BURKITT LYMPHOMA. Thomas N, Dreval K et al. Blood. 2022 Oct 6:blood.2022016534. doi: 10.1182/blood.2022016534. PMID: 36201743

### SHM regions

Genome-wide discovery of somatic regulatory variants in diffuse large B-cell lymphoma. Arthur et al. Nat Commun. 2018 Oct 1;9(1):4001. doi: 10.1038/s41467-018-06354-3.

Super-enhancer hypermutation alters oncogene expression in B cell lymphoma. Bal E et al. Nature. 2022 Jul;607(7920):808-815. doi: 10.1038/s41586-022-04906-8. Epub 2022 Jul 6.
