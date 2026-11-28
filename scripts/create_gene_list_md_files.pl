#!/usr/bin/env perl
use strict;
use Data::Dumper;
my %gene_tiers;
my %entity_genes;
my $dryrun = 0;
my @ordered_references; #oldest first
my %full_references;
my %reference_date;
my %gene_refs_by_entity;
my %ref_genes;
my %ref_entities;
my %entity_totals;
my %citations_methods;
my %citation_genes;
my %gene_ashm;

my %gene_experimental;


my %entity_urls;
$entity_urls{"DLBCL"}="https://raw.githubusercontent.com/morinlab/LLMPP/main/resources/curated/dlbcl_genes.tsv";
$entity_urls{"BL"}="https://raw.githubusercontent.com/morinlab/LLMPP/main/resources/curated/bl_genes.tsv";
$entity_urls{"FL"}="https://raw.githubusercontent.com/morinlab/LLMPP/main/resources/curated/fl_genes.tsv";

# this script accomplishes multiple tasks. See the outputs below. 

# Markdown outputs
# 1. grid of all entities and all genes
my $md_overall = "all_entities.md"; 

# 2. Master markdown with all the references used for the gene lists
my $master = "Papers.md";

# 3. per-study summary pages (i.e. those in the list from 2.) with this naming format:
# papers/$ref.md

# 4. Series of files with this naming pattern where the markdown is the gene list for that entity 
# and the tsv file summarizes the tiers per gene
# $entity_genes.md
# $entity_tiers.tsv

# 5. Table for home page that provides the summary and links for all entities 

my $home_summary = "home_table.md";
my $fl_file = "resources/curated/fl_genes.tsv";
my $pmbl_file = "resources/curated/PMBL_HL_MGZL.tsv";
my $mzl_file = "resources/curated/mzl_genes.tsv";
my $citations_file = "resources/curated/citations_methods.tsv";
my $dlbcl_file = "resources/curated/dlbcl_genes.tsv";
my $bl_file = "resources/curated/bl_genes.tsv";
my $mcl_file = "resources/curated/mcl_genes.tsv";
my %gene_entity_qc;
my %gene_entity_qc_score;



        
open REFS, $citations_file or die "$!\n";
while(<REFS>){
    chomp;
    s/\"//g;
    my ($citekey,$method,$date,$data,$EGA,$dbgap,$full_reference) = split /\t/;
    $reference_date{$citekey} = $date;
    $full_references{$citekey} = $full_reference;
    $citations_methods{$citekey} = $method;
    push @ordered_references, $citekey;
}


sub load_tiers{
    open PMBL, $pmbl_file or die "$!\n";
    while(<PMBL>){
        chomp;
        next if /^Gene/;
        my @c = split /\t/;
        my $gene = $c[0];
        my $tier = $c[1];
        my $citekey = $c[3];
        $gene_tiers{$gene}{"PMBL"} = $tier;
        $entity_totals{"PMBL"}{$tier}++;
        $entity_genes{"PMBL"}{$gene} = $tier;
        $gene_refs_by_entity{$gene}{"PMBL"} = $citekey unless $citekey eq "";
        $citation_genes{$citekey}{$gene}++;
    }
    close PMBL;
    open MZL, $mzl_file or die "$!\n";
    while(<MZL>){
        chomp;
        next if /^gene/;
        my @c = split /\t/;
        my $gene = $c[0];
        my $tier = $c[2];
        my $citekey = $c[7];
        $entity_totals{"MZL"}{$tier}++;
        $gene_tiers{$gene}{"MZL"} = $tier;
        $entity_genes{"MZL"}{$gene} = $tier;
        $gene_refs_by_entity{$gene}{"MZL"} = $citekey unless $citekey eq "";
        $citation_genes{$citekey}{$gene}++;
    }
    close MZL;
    open DLBCL, $dlbcl_file or die "$! DLBCL\n";
    while(<DLBCL>){
        chomp;
        next if /^Gene/;
        my @cols = split /\t/;
        my $gene = $cols[0];
        my $tier = $cols[1];
        my $ashm = $cols[2];
        if($ashm eq "TRUE"){
            $gene_ashm{$gene}=1;
        }
        my $qc = $cols[3];
        my $score = $cols[4];
        my $citekey = $cols[5];
        my $effect = $cols[7];
        my $effect_citekey = $cols[9];
        if($effect ne ""){
            $gene_experimental{$gene}{"FE"} = $effect_citekey;
        }

        #deprecated (no longer used)
        if($ashm eq "a"){
            $ashm = ", aSHM";
        }elsif($ashm eq "noncoding"){
            $ashm = ", noncoding";
        }
        ####
        
        if($score){
            $gene_entity_qc_score{$gene}{"DLBCL"} = $score;
        }
        
        if($qc eq "FAIL"){
            #$qc = "-F";
            $gene_entity_qc{$gene}{"DLBCL"} = $qc;
            #no longer relevant. Tier is embedded in file
            #$tier = "3";
        }elsif($qc eq "PASS"){
            $gene_entity_qc{$gene}{"DLBCL"} = $qc;
        }else{
            $qc = ""; #override NA values 

        }
        $gene_tiers{$gene}{"DLBCL"} = $tier;
        
        $entity_totals{"DLBCL"}{$tier}++;
        $entity_genes{"DLBCL"}{$gene} = $tier;
        $gene_refs_by_entity{$gene}{"DLBCL"} = $citekey;

        $citation_genes{$citekey}{$gene}++;
    }
    close DLBCL;
    open MCL, $mcl_file or die "$!\n";
    while(<MCL>){
        chomp;
        next if /^Gene/;
        my @cols = split /\t/;
        my $gene = $cols[0];
        my $tier = $cols[1];
        my $ashm = $cols[2];
        if($ashm eq "a"){
            $ashm = ", aSHM";
        }elsif($ashm eq "noncoding"){
            $ashm = ", noncoding";
        }
        $gene_tiers{$gene}{"MCL"} = $tier;
        $entity_genes{"MCL"}{$gene} = $tier;
        $entity_totals{"MCL"}{$tier}++;
        my $citekey = $cols[15];
        $gene_refs_by_entity{$gene}{"MCL"} = $citekey;
        $citation_genes{$citekey}{$gene}++;
    }
    close MCL;
    open BL, $bl_file or die "$!\n";
    while(<BL>){
        chomp;
        next if /^Gene/;
        my @cols = split /\t/;
        my $gene = $cols[0];
        my $tier = $cols[1];
        my $ashm = $cols[2];
        my $qc = $cols[3];
        my $score = $cols[4];
        my $citekey = $cols[5];

        
        if($score){
            $gene_entity_qc_score{$gene}{"BL"} = $score;
        }
        if($qc eq "FAIL"){
            #$qc = "-F";
            $gene_entity_qc{$gene}{"BL"} = $qc;
            $tier = "3";
        }elsif($qc eq "PASS"){
            $gene_entity_qc{$gene}{"BL"} = $qc;
        }else{
            $qc = "";

        }
        
        $entity_totals{"BL"}{$tier}++;
        $gene_tiers{$gene}{"BL"} = $tier;
        $entity_genes{"BL"}{$gene} = $tier;
        $gene_refs_by_entity{$gene}{"BL"} = $citekey;
        $citation_genes{$citekey}{$gene}++;
    }
    close BL;
    open FL, $fl_file or die "$!\n";
    while(<FL>){
        chomp;
        next if /^Gene/;
        my @cols = split /\t/;
        my $gene = $cols[0];
        my $tier = $cols[1];
        my $ashm = $cols[2];
        my $qc = $cols[3];
        my $score = $cols[4];
        my $citekey = $cols[5];
        if($score){
            $gene_entity_qc_score{$gene}{"FL"} = $score;
        }
        if($qc eq "FAIL"){
            $qc = "-F";
            $gene_entity_qc{$gene}{"FL"} = $qc;
            $tier = "3";
        }
        $entity_totals{"FL"}{$tier}++;
        $gene_tiers{$gene}{"FL"} = $tier;
        $entity_genes{"FL"}{$gene} = $tier;
        $gene_refs_by_entity{$gene}{"FL"} = $citekey;
        $citation_genes{$citekey}{$gene}++;
    }
    close FL;

}

sub to_stars{
    my $score = shift;
    if($score eq "Germline"){
        return("*$score*");
    }
    my $n = 0;
    my $string;
    my $empty = 5 - $score;
    while($score>0){
        $string.= "&starf; ";
        $score--;
    }
    while($empty>0){
        $string.= "&star; ";
        $empty--;
    }

    return($string);
}


load_tiers();

print Dumper %gene_experimental;
print "ENTITY: PMBL\n";
print Dumper $entity_genes{"PMBL"};
print "=====\n";
open OUTMD, ">$md_overall" or die "$!\n";
#print Dumper %gene_refs_by_entity;
my @entities = ("BL","DLBCL","FL","PMBL","MCL","MZL");
my $header = "Gene";
my $md_header = "|Gene";
my $md_2 = "|:-:";
for(@entities){
    $header .= "\t$_";
    $md_header .= "|$_";
    $md_2 .= "|:-:";
}
$md_2 .="|\n";
$md_header .= "|\n";
print OUTMD $md_header;
print OUTMD $md_2;

#print "$header\n";
for my $gene (sort keys %gene_tiers){
    my $line = "$gene";
    my $md_line = "|[$gene]($gene)";
    for my $entity (@entities){
        $line .= "\t$gene_tiers{$gene}{$entity}";
        if(defined $gene_tiers{$gene}{$entity}){
            $md_line .= "|![$entity](images/icons/$entity\_tier$gene_tiers{$gene}{$entity}.png)";
        }else{
            $md_line .= "|$gene_tiers{$gene}{$entity}";
        }
        #$md_line .= "|$gene_tiers{$gene}{$entity}";
    }
    $md_line .= "|\n";
    print OUTMD $md_line;
    #print "$line\n";
}
close OUTMD;
open HOME, ">$home_summary" or die "$!\n";
print HOME "|entity|Tier 1 (high-confidence)|Tier 2 (low-confidence)|Tier 3 (retired) |\n|:-:|:-:|:-:|:-:|\n";
my @tiers = ("1","2","3");
my %gene_table_lines;
for my $entity (@entities){
    my $out = $entity . "_genes.md";
    my $out1 = $entity . "_tiers.tsv";
    open OUT, ">$out" or die "$!\n";
    print OUT "---\n";
    print OUT "title: '" . $entity . " genes'\n";
    print OUT "bibliography: 'morinlab.bib'\n";
    print OUT "csl: 'NLM.csl'\n";
    print OUT "link-citations: true\n";
    print OUT "---\n\n";
    open OUT1, ">$out1" or die "$!\n";
    #print OUT "# $entity genes\n\n";
    print OUT "## Origins of $entity genes\n\n";
    print OUT "![]($entity\_sankey-1.svg)\n\n";
    print OUT1 "Gene\t$entity\n";
    if(defined $entity_urls{$entity}){
        print HOME "|$entity [(tsv)]($entity_urls{$entity})|";
    }else{
        print HOME "|$entity|";
    }
    
    for my $gene_tier (@tiers){
        my $out3 = "$entity\_Tier$gene_tier.md";
        open OUT3, ">$out3";
        my @genes = keys %{$entity_genes{$entity}};
        my $ng = 0;
        if(defined $entity_totals{$entity}{$gene_tier}){
            $ng = $entity_totals{$entity}{$gene_tier};
        }
        my $entity_lc = lc($entity);
        print HOME "[$ng genes]($entity\_genes#tier-$gene_tier-$entity_lc-genes)|";
        
        my @lines;
        my @fail_lines;
        for my $gene (sort @genes){
            my $ref = "[";
            my $tier = $gene_tiers{$gene}{$entity};
            if($gene_tier ==1){
                print OUT1 "$gene\t$tier\n";
            }
            next unless $gene_tier eq $tier;
            my $tier_2 = $entity_genes{$entity}{$gene};
            my %refs;
            my $firstref = $gene_refs_by_entity{$gene}{$entity};
            my $firstrefform;
            $firstref =~ /([a-z\-äöüßÄÖÜ]+)/;
            my $name = $1;
            $name =~ s/(\w)/uc($1)/e;
            if($firstref eq "NA" || $firstref eq ""){
                $firstrefform = "";
            }else{
                $firstrefform = "[$name et al](papers/$firstref)";
                $ref_genes{$firstref}{$gene}{$entity}++;
                $ref_entities{$firstref}{$entity}++;
            }
            my @other_lists;
            for my $ent (@entities){
                
                
                

                if(defined $gene_tiers{$gene}{$ent}){
                    my $this_tier = $gene_tiers{$gene}{$ent};
                    $gene_table_lines{$gene}{$ent} = $this_tier;
                    next if $ent eq $entity;
                    
                    my $lcent = lc($ent);
                    push @other_lists, "[$ent]($ent\_genes#tier-$this_tier-$lcent-genes)";
                } 
            }
            #for my $refkey (sort keys %refs){
            #    if($ref ne "["){
            #        $ref .= "; \@$refkey";
            #    }else{
            #        $ref = "[@" . $refkey;
            #    }
            #}
            #if($ref){
            #    $ref .= "]";

           #}
           #if($ref eq "[@]" || $ref eq "[]"){
            #$ref = "";
           #}
           #if(defined $gene_entity_qc{$gene}{$entity}){
           # $tier_2 = 2 . $gene_entity_qc{$gene}{$entity};
           # push @fail_lines, "|[$gene]($gene)|$tier_2|$firstrefform|$ref|\n";
           #}else{
            my $summary;
           #if($firstref eq "NA" || $firstref eq ""){
            $summary = "$entity Tier " . $tier_2;# . " GE";
           #}else{
           # $summary = "Tier " . $tier_2 . " GE[\@$firstref]";
           #}
           
           #if(defined $gene_experimental{$gene}{"FE"}){
           # $summary .= ", FE[\@$gene_experimental{$gene}{'FE'}]";
           #}
           #if(defined $gene_experimental{$gene}{'CE'}){
           # $summary .= ", CE[\@$gene_experimental{$gene}{'CE'}]";
           #}
           #if(defined $gene_ashm{$gene}){
           # $summary .= ", aSHM";
           #}
           my $others;
           for(@other_lists){
            $others .= "$_, ";
           }
           $others =~ s/,\s+$//;
           push @lines, "|[$gene]($gene)|$summary|$firstrefform|$others|\n";
           #}
             
        }
        my $pass = @lines;
        my $fail = @fail_lines;
        if($gene_tier ==1){
            print OUT "## Tier $gene_tier, high-confidence $entity genes\n\n";
        }elsif($gene_tier == 2){
            print OUT "## Tier $gene_tier, low-confidence $entity genes\n\n";
        }else{
            print OUT "## Tier $gene_tier, retired $entity genes\n\n";
        }
        print OUT "### *$ng total*\n\n";
        if($gene_tier eq "2" && $fail){
            print OUT "### This includes *$fail genes failed QC (2-F)\n";
        }
        print OUT3 "|Gene|Status| First $entity study | Other lists | \n";
        print OUT3 "|:-|:-|:---|:---|\n";
        
        for(@lines){
            print OUT3;
        }
        for(@fail_lines){
            print OUT;
        }
        print OUT "\n";
    }
    print HOME "\n";
    print OUT3 "\n# References\n";
    close OUT;
    close OUT1;
    # run pandoc
    #my $out_pandoc = $out;
    #$out_pandoc =~ s/_temp//;
    #my $cmd = "pandoc --citeproc $out --bibliography ./morinlab.bib --from markdown --to gfm |";
    #open PANDOC, $cmd or die "$!\n";
    #open FINAL, ">$out_pandoc";
    #while(<PANDOC>){
    #    s/[\(\)]//g;
    #    s/\](\S+)/]($1)/;
    #    print FINAL;
    #}
    #close PANDOC;
    #close FINAL;
}
#print Dumper $gene_tiers{"ZC3H12A"}; die;

#for my $ref (keys %ref_genes{

#})

my %tier_text;
$tier_text{"1"} = "High-confidence XXX gene";
$tier_text{"2"} = "Role of YYY mutations in XXX requires confirmation";
$tier_text{"3"} = "Mutations are unlikely to be relevant to XXX";

for my $gene(keys %gene_table_lines){
    #next unless $gene eq "CREBBP";
    open OUT_GENE, ">/Users/rmorin/git/LLMPP.wiki/table1_$gene.md";
    print OUT_GENE "|Entity|Tier|Description              |\n";
    print OUT_GENE "|:----:|:----:|------------------------------|\n";
    
    for my $entity( sort keys %{$gene_table_lines{$gene}}){
        my $tier = $gene_table_lines{$gene}{$entity};
        my $text = $tier_text{$tier};
        $text =~ s/XXX/$entity/;
        $text =~ s/YYY/$gene/;
        print OUT_GENE "|![$entity](images/icons/$entity\_tier$tier.png) | $tier | $text|\n";
    }
    close OUT_GENE;
    
    
}
die;
open M, ">$master" or die "$!\n";
print M "---\n";
print M "title: 'Studies'\n";
print M "bibliography: 'morinlab.bib'\n";
print M "---\n\n";

print M "|Year|Focus|Sequencing Method|Novel genes| Tier 1 (%)|Example gene|Study|\n|:-:|:-:|:-:|:-:|:-:|:-:|:-------:|\n";
my %lines_years;
my %study_focus;
for my $ref (keys %ref_genes){
    my %ent_tier_total;
    my $markdown = "papers/$ref.md";
    open OUT, ">$markdown" or die "$!\n";
    print OUT "---\n";
    print OUT "title: ''\n";
    print OUT "bibliography: 'morinlab.bib'\n";
    #print OUT "csl: 'NLM.csl'\n";
    #print OUT "link-citations: true\n";
    print OUT "---\n\n";
    print OUT "# \@$ref\n";
    my $table_2_lines = "\n";

    my $tier_1_lines = "## Novel genes reported in this study\n\n### Tier 1\n";
    my $tier_2_lines = "### Tier 2\n";
    my $tier_3_lines = "### Tier 3\n";
    #check whether this study has genes with QC results
    my @study_genes = keys %{$ref_genes{$ref}};

    my @all_ents = keys %{$ref_entities{$ref}};
    my $has_qc;
    a:
    for my $e (@all_ents){
        for my $g (@study_genes){
            if(defined $gene_entity_qc{$g}{$e}){
               $has_qc = 1;
               last a;
            }
        }
    }
    my $n_ents = @all_ents;

    my $h1 = "|New gene";
    my $h2 = "|:-";
    
    for(@all_ents){
        $h1 .= "|$_ tier";
        $h2 .= "|:-:";
        
    }
    if($has_qc){
        $h1 .= "| Average variant quality | QC outcome ";
        $h2 .= "|:-:|:-:";
    }
    $tier_1_lines .= "$h1|\n$h2|\n";
    $tier_2_lines .= "$h1|\n$h2|\n";
    $tier_3_lines .= "$h1|\n$h2|\n";
    
    my $any_t1;
    my $any_t2;
    my $any_t3;
    #$table_2_lines .= "$h1|\n$h2|\n";
    for my $gene (sort keys %{$ref_genes{$ref}}){
        my @ents = sort keys %{$ref_genes{$ref}{$gene}};
        
         
        my $new_line = "|[$gene](../$gene)";
        my $t1;

        my $t3;
        for (@all_ents){
            my $tier = $gene_tiers{$gene}{$_};
            if($tier eq "1" || $tier eq "2"|| $tier eq "3"){
                $ent_tier_total{$_}{$tier}++;
                if($tier eq "1"){
                    $t1++;
                }elsif($tier eq "3"){
                    $t3++;
                }
            }
            $new_line .= "|$tier ";
        }
        if($has_qc){
            my $qual;
            my $outcome;
            for (@all_ents){
                if(defined $gene_entity_qc{$gene}{$_}){
                   $qual = to_stars($gene_entity_qc_score{$gene}{$_});
                   $outcome = $gene_entity_qc{$gene}{$_};
                }
            }
              
            $new_line .= "|$qual|$outcome "; #quality value in stars and summary (Pass or Fail)
        }
        $new_line .= "|\n";
        if($t1){
            $tier_1_lines .= $new_line;
            $any_t1++;
        }elsif($t3){
            $tier_3_lines .= $new_line;
            $any_t3++;
        }else{
            $tier_2_lines .= $new_line;
            $any_t2++;
        }

    }
    
    print OUT "## Summary of novel genes\n\n";
    print OUT "|Entity| Tier 1 genes| Tier 2 genes|Tier 3 genes|\n";
    print OUT "|:-:|:-:|:-:|:-:|\n";
    my %ent_totals;
    for (@all_ents){
        $ent_tier_total{$_}{'1'} = 0 unless defined $ent_tier_total{$_}{'1'};
        $ent_tier_total{$_}{'2'} = 0 unless defined $ent_tier_total{$_}{'2'};
        $ent_tier_total{$_}{'3'} = 0 unless defined $ent_tier_total{$_}{'3'};
        print OUT "|$_|$ent_tier_total{$_}{'1'}|$ent_tier_total{$_}{'2'}|$ent_tier_total{$_}{'3'}|\n";
        $ent_totals{$_} = $ent_tier_total{$_}{'1'} + $ent_tier_total{$_}{'2'} + $ent_tier_total{$_}{'3'};
    }
    my $best_ent;
    my $best_ent_tot=0;
    for(keys %ent_totals){
        if($ent_totals{$_} > $best_ent_tot){
            $best_ent = $_;
            $best_ent_tot = $ent_totals{$_};
        }
    }
    $study_focus{$ref} = $best_ent;
    #MERMAID
    my $mermaid;
    $mermaid .= "```mermaid\n";
    $mermaid .= "---\n";
    $mermaid .= "config:\n";
    $mermaid .= "    sankey:\n";
    $mermaid .= "        showValues: true\n";
    $mermaid .= "        linkColor: target\n";
    $mermaid .= "        width: 600\n";
    $mermaid .= "        height: 300\n";
    $mermaid .= "        nodeAlignment: right\n";
    $mermaid .= "        prefix: '('\n";
    $mermaid .= "        suffix: ' genes)'\n";
    $mermaid .= "---\n";
    $mermaid .= "sankey-beta\n";
    $mermaid .= "This study, New Tier 1, $ent_tier_total{$best_ent}{'1'}\n";
    $mermaid .= "New Tier 1, $best_ent Tier 1, $ent_tier_total{$best_ent}{'1'}\n";
    #$mermaid .= "This study, $best_ent Tier 2, $ent_tier_total{$best_ent}{'2'}\n";
    $mermaid .= "This study, New Tier 2, $ent_tier_total{$best_ent}{'2'}\n";
    $mermaid .= "New Tier 2, $best_ent Tier 2, $ent_tier_total{$best_ent}{'2'}\n";
    $mermaid .= "This study, New Tier 3, $ent_tier_total{$best_ent}{'3'}\n";
    $mermaid .= "New Tier 3, $best_ent Tier 3, $ent_tier_total{$best_ent}{'3'}\n";
    my $diff1 = $entity_totals{$best_ent}{"1"} - $ent_tier_total{$best_ent}{'1'};
    $mermaid .= "All other $best_ent studies, $best_ent Tier 1, $diff1\n";
    my $diff2 = $entity_totals{$best_ent}{"2"} - $ent_tier_total{$best_ent}{'2'};
    $mermaid .= "All other $best_ent studies, $best_ent Tier 2, $diff2\n";
    my $diff3 = $entity_totals{$best_ent}{"3"} - $ent_tier_total{$best_ent}{'3'};
    $mermaid .= "All other $best_ent studies, $best_ent Tier 3, $diff3\n";
    $mermaid .= "```\n";
    print OUT "$mermaid\n";
    if($any_t1){
        print OUT $tier_1_lines;
        print OUT "\n";
    }
    if($any_t2){
        print OUT $tier_2_lines;
        print OUT "\n";
    }
    if($any_t3){
        print OUT $tier_3_lines;
        print OUT "\n";
    }
    print OUT "\n# Details\n\n";
    close OUT;
    print "$ref\n";
    #print Dumper %ent_tier_total;die;
    #die;
    $ref =~ /(\d{4})[a-z]*$/;
    
    my $year = $1;
    my @g = sort keys %{$citation_genes{$ref}};
    my $ng = @g;
    my $eg = $g[0];
    my $percent = 100 * $ent_tier_total{$best_ent}{'1'}/$ng;
    $percent = sprintf("%.1f",$percent);
    my $line = "|$year|$study_focus{$ref}|$citations_methods{$ref}|$ng|$ent_tier_total{$best_ent}{'1'} ($percent)|$eg|[\@$ref](papers/$ref.md)|";
    if(defined $lines_years{$year}){
        my @inner = @{$lines_years{$year}};
        push @inner, $line;
        $lines_years{$year} = \@inner;
    }else{
        $lines_years{$year} = [$line];
    }
}
print Dumper %lines_years;
for my $year (sort keys %lines_years){
    for my $line (@{$lines_years{$year}}){
        print M "$line\n";
    }
}
print M "\n# References\n\n";
close M;
