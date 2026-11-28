#!/usr/bin/env perl
use strict;
use Data::Dumper;
my $out_full = "resources/curated/gene_history_full.tsv";
my $out_first = "resources/curated/gene_history_first.tsv";

chomp(my @all_genes = `tail -q -n +2 resources/curated/*genes.tsv | cut -f 1 | grep -v ene | sort -u`);

#my $history_only = 1; #skip all md file steps
my $history_only;
my $dont_update_md = 1; #skip updates to existing md files

open OUTFULL, ">$out_full" or die "$!\n";
open OUTFIRST, ">$out_first" or die "$!\n";

#chomp(my @md = `ls ~/git/LLMPP.wiki/*.md`);
my @md;
for(@all_genes){
    push @md, "/Users/rmorin/git/LLMPP.wiki/$_.md";
}
# TO DO: Load from gene lists instead and flag missing md files too
my %gene_origin;
my %gene_entity_pub;
my %gene_entity;
my %gene_tiers;
my %gene_refs_by_entity;
my %reference_date;
my %full_references;
my @ordered_references; #oldest first

open REFS, "resources/curated/citations_methods.tsv" or die "$!\n";
while(<REFS>){
    chomp;
    s/\"//g;
    my @cols = split /\t/;
    my $citekey = $cols[0];
    my $date = $cols[2];
    my $full_reference = $cols[$#cols];
    $reference_date{$citekey} = $date;
    $full_references{$citekey} = $full_reference;
    push @ordered_references, $citekey;
}



sub history_graph{
    my $gene = shift;
    my %cites;
    my %ref_entity;
    my @unordered;
    print Dumper %{$gene_refs_by_entity{$gene}};
    for my $entity (keys %{$gene_refs_by_entity{$gene}}){
        if(defined $gene_refs_by_entity{$gene}{$entity}){
            my $cite = $gene_refs_by_entity{$gene}{$entity};
            unless($cite eq ""){
                $ref_entity{$cite} = $entity;
                print "$cite\t$gene\n";
                push @unordered, $cite;
            #if(defined $reference_date{$cite}){
                $cites{$cite}=1;
            }
            #}
        }
    }
    #get them in order per @ordered_references
    my @ordered;
    
    for(@ordered_references){
        if(defined $cites{$_}){
            push @ordered, $_;
            print "MATCH: $_\n";
        }else{
            #push @unordered, $_;
            print "NO MATCH: $_\n";
        }
    }
    ##```mermaid
    ##%%{init: { 'logLevel': 'debug', 'theme': 'dark' } }%%
    ##timeline
    ##    title Publication timing
    ##      2012 : Braggio : MZL
    ##      2013 : Beà : MCL
    ##      2017 : Reddy : DLBCL
    ##```

    if(@ordered){
        my $reftext = "```mermaid\n%%{init: { 'logLevel': 'debug', 'theme': 'dark' } }%%\ntimeline\n";
        $reftext .= "    title Publication timing\n";
        #print "$gene\n";
        my $n = 1;
        for(@ordered){
            my $ref_detail = $full_references{$_};
            my $date = $reference_date{$_};
            $ref_detail =~ s/\"//g;
            $ref_detail =~ s/\d+\.\s+//;
            $ref_detail =~ /(\w+)/;
            my $ref_firstname = $1;
            $reftext.= "      $date : $ref_firstname : $ref_entity{$_}\n";
            $n++;
        }
        $reftext .= "```\n";
        return($reftext);
        
    }else{
        my $reftext = "```mermaid\n%%{init: { 'logLevel': 'debug', 'theme': 'dark' } }%%\ntimeline\n";
        $reftext .= "    title Publication timing\n";
        #print "$gene\n";
        my $n = 1;
        for(@unordered){
            print "citekey: $_\n";
            my $ref_detail = $full_references{$_};
            print "DETAIL: $ref_detail\n";
            my $date = $reference_date{$_};
            $ref_detail =~ s/\"//g;
            $ref_detail =~ s/\d+\.\s+//;
            $ref_detail =~ /(\w+)/;
            my $ref_firstname = $1;
            $reftext.= "      $date : $ref_firstname : $ref_entity{$_}\n";
            $n++;
        }
        $reftext .= "```\n";
        return($reftext);
    }
    return("");
}


sub compare_dates{
    my $earlier;
    my $first = shift;
    my $second = shift;
    if($first eq "Unknown"){
        return($second);
    }
    if($second eq "Unknown"){
        return($first);
    }
    $first =~ /[^\d]+(\d+)/;
    my $first_year = $1;
    $second =~ /[^\d]+(\d+)/;
    my $second_year = $1;
    #print "$first_year vs $second_year\n";
    if($first_year < $second_year){
        $earlier = $first;
    }else{
        $earlier = $second;
    }
    #print "PICK: $earlier\n";
    return($earlier);
}


sub load_tiers{
    open PMBL, "resources/curated/PMBL_HL_MGZL.tsv" or die "$!\n";
    while(<PMBL>){
        chomp;
        next if /^gene/;
        my @c = split /\t/;
        my $gene = $c[0];
        my $tier = $c[1];
        my $citekey = $c[3];
        $gene_tiers{$gene}{"PMBL"} = $tier;
        $gene_refs_by_entity{$gene}{"PMBL"} = $citekey;
    }
    close PMBL;
    open MZL, "resources/curated/mzl_genes.tsv" or die "$!\n";
    while(<MZL>){
        chomp;
        next if /^gene/;
        my @c = split /\t/;
        my $gene = $c[0];
        my $tier = $c[2];
        my $citekey = $c[7];
        $gene_tiers{$gene}{"MZL"} = $tier;
        $gene_refs_by_entity{$gene}{"MZL"} = $citekey unless $citekey eq "";
    }
    close MZL;
    open DLBCL, "resources/curated/dlbcl_genes.tsv" or die "$! DLBCL\n";
    while(<DLBCL>){
        chomp;
        next if /^Gene/;
        my @cols = split /\t/;

        my $gene = $cols[0];
        my $tier = $cols[1];
        my $ashm = $cols[2];
        my $qc = $cols[3];
        my $score = $cols[4];
        my $citekey = $cols[5];
      
        $gene_tiers{$gene}{"DLBCL"} = $tier;
        $gene_refs_by_entity{$gene}{"DLBCL"} = $citekey unless $citekey eq "";
    }
    close DLBCL;
    open MCL, "resources/curated/mcl_genes.tsv" or die "$!\n";
    while(<MCL>){
        chomp;
        next if /^Gene/;
        my @cols = split /\t/;
        my $gene = $cols[0];
        my $tier = $cols[1];
        $gene_tiers{$gene}{"MCL"} = $tier;
     
        my $citekey = $cols[15];
        $gene_refs_by_entity{$gene}{"MCL"} = $citekey unless $citekey eq "";
    }
    close MCL;
    open BL, "resources/curated/bl_genes.tsv" or die "$!\n";
    while(<BL>){
        chomp;
        next if /^Gene/;
        my @cols = split /\t/;
        my $gene = $cols[0];
        my $tier = $cols[1];
        my $citekey = $cols[5];
        $gene_tiers{$gene}{"BL"} = $tier;
        $gene_refs_by_entity{$gene}{"BL"} = $citekey;
    }
    close BL;
    open FL, "resources/curated/fl_genes.tsv" or die "$!\n";
    while(<FL>){
        chomp;
        next if /^Gene/;
        my @cols = split /\t/;
        my $gene = $cols[0];
        my $tier = $cols[1];
        $gene_tiers{$gene}{"FL"} = $tier;
        my $citekey = $cols[9];
        $gene_refs_by_entity{$gene}{"FL"} = $citekey unless $citekey eq "";
    }
    close FL;

}

sub load_origins{
    #print "LOAD\n";
    open ORIGINS, "resources/curated/dlbcl_genes.tsv" or die "$!\n";
    while(<ORIGINS>){
        next if /citekey/;
        my @cols = split /\t/;
        my $citekey = $cols[5];
        if($citekey && $citekey ne "NA"){
            $gene_origin{$cols[0]} = $cols[7];
            $gene_entity_pub{$cols[0]}{"DLBCL"} = $citekey;
            $gene_entity{$cols[0]} = "DLBCL";
        }else{
            $gene_origin{$cols[0]} = "Unknown";
            $gene_entity{$cols[0]} = "DLBCL";
            #$gene_entity_pub{$cols[0]}{"DLBCL"} = "Unknown";
        }
    }
    #print Dumper $gene_origin{"ACTB"}; 
    close ORIGINS;
    open ORIGINS, "resources/curated/bl_genes.tsv" or die "$!\n";
    while(<ORIGINS>){
         next if /citekey/;
        my @cols = split /\t/;
        if($cols[5]  && $cols[5] ne "NA"){
            $gene_entity_pub{$cols[0]}{"BL"} = $cols[5];
            if(defined $gene_origin{$cols[0]}){
                
                unless($gene_origin{$cols[0]} eq $cols[5]){
                    my $best = compare_dates($cols[5],$gene_origin{$cols[0]});
                    if($best ne $gene_origin{$cols[0]}){
                        $gene_origin{$cols[0]} = $best;
                        $gene_entity{$cols[0]} = "BL";
                    }
                    
                    #print "$cols[0]: $best\n";
                }
            }else{
                $gene_origin{$cols[0]} = $cols[5];
                $gene_entity{$cols[0]} = "BL";
                #print "$cols[0]\tBIRTH: $cols[3]\n";
            }
            
        }else{
            if(!defined $gene_origin{$cols[0]}){
                $gene_origin{$cols[0]} = "Unknown";
                $gene_entity{$cols[0]} = "BL";
            }
            #$gene_entity_pub{$cols[0]}{"BL"} = "Unknown";
        }
    }
    close ORIGINS;
    # print Dumper $gene_origin{"ACTB"}; 
    open ORIGINS, "resources/curated/fl_genes.tsv" or die "$!\n";
    while(<ORIGINS>){
         next if /citekey/;
        my @cols = split /\t/;
        if($cols[5] && $cols[5] ne "NA"){
            $gene_entity_pub{$cols[0]}{"FL"} = $cols[5];
            if(defined $gene_origin{$cols[0]}){
                unless($gene_origin{$cols[0]} eq $cols[5]){
                    my $best = compare_dates($cols[5],$gene_origin{$cols[0]});
                    if($best ne $gene_origin{$cols[0]}){
                        $gene_origin{$cols[0]} = $best;
                        $gene_entity{$cols[0]} = "FL";
                    }
                    #print "$cols[0]: $best $cols[9],$gene_origin{$cols[0]}\n";
                }
            }else{
                $gene_origin{$cols[0]} = $cols[5];
                $gene_entity{$cols[0]} = "FL";
                #print "$cols[0]\tBIRTH: $cols[9]\n";
            }
            
        }else{
            if(!defined $gene_origin{$cols[0]}){
                print "ADDING $cols[0] for FL\n";
                $gene_origin{$cols[0]} = "Unknown";
                $gene_entity{$cols[0]} = "FL";
            }
            #$gene_entity_pub{$cols[0]}{"FL"} = "Unknown";
        }
    }
    close ORIGINS;
    # print Dumper $gene_origin{"ACTB"}; die;
    open ORIGINS, "resources/curated/mcl_genes.tsv" or die "$!\n";
    while(<ORIGINS>){
         next if /citekey/;
        chomp;
        my @cols = split /\t/;
        if($cols[15]  && $cols[15] ne "NA"){
            $gene_entity_pub{$cols[0]}{"MCL"} = $cols[15];
            if(defined $gene_origin{$cols[0]}){
                unless($gene_origin{$cols[0]} eq $cols[15]){
                    my $best = compare_dates($cols[15],$gene_origin{$cols[0]});
                    if($best ne $gene_origin{$cols[0]}){
                        $gene_origin{$cols[0]} = $best;
                        $gene_entity{$cols[0]} = "MCL";
                    }
                    #print "$cols[0]: $best $cols[14],$gene_origin{$cols[0]}\n";
                }
            }else{
                $gene_origin{$cols[0]} = $cols[15];
                $gene_entity{$cols[0]} = "MCL";
                #print "$cols[0]\tBIRTH: $cols[14]\n";

            }
            
        }else{
            if(!defined $gene_origin{$cols[0]}){
                $gene_origin{$cols[0]} = "Unknown";
                $gene_entity{$cols[0]} = "MCL";
            }
            #$gene_entity_pub{$cols[0]}{"MCL"} = "Unknown";
        }
    }
    close ORIGINS;
    # print Dumper $gene_origin{"ACTB"}; die;
    open ORIGINS, "resources/curated/mzl_genes.tsv" or die "$!\n";
    while(<ORIGINS>){
         next if /citekey/;
        chomp;
        my @cols = split /\t/;
        if($cols[7]  && $cols[7] ne "NA"){
            $gene_entity_pub{$cols[0]}{"MZL"} = $cols[7];
            if(defined $gene_origin{$cols[0]}){
                unless($gene_origin{$cols[0]} eq $cols[7]){
                    my $best = compare_dates($cols[7],$gene_origin{$cols[0]});
                    if($best ne $gene_origin{$cols[0]}){
                        $gene_origin{$cols[0]} = $best;
                        $gene_entity{$cols[0]} = "MZL";
                    }
                    #print "$cols[0]: $best $cols[14],$gene_origin{$cols[0]}\n";
                }
            }else{
                $gene_origin{$cols[0]} = $cols[7];
                $gene_entity{$cols[0]} = "MZL";
                #print "$cols[0]\tBIRTH: $cols[14]\n";

            }
            
        }else{
            if(!defined $gene_origin{$cols[0]}){
                $gene_origin{$cols[0]} = "Unknown";
                $gene_entity{$cols[0]} = "MZL";
            }
            #$gene_entity_pub{$cols[0]}{"MCL"} = "Unknown";
        }
    }
    close ORIGINS;
    open ORIGINS, "resources/curated/PMBL_HL_MGZL.tsv" or die "$!\n";
    while(<ORIGINS>){
         next if /citekey/;
        chomp;
        my @cols = split /\t/;
        if($cols[3]  && $cols[3] ne "NA"){
            $gene_entity_pub{$cols[0]}{"PMBL"} = $cols[3];
            if(defined $gene_origin{$cols[0]}){
                unless($gene_origin{$cols[0]} eq $cols[3]){
                    my $best = compare_dates($cols[3],$gene_origin{$cols[0]});
                    if($best ne $gene_origin{$cols[0]}){
                        $gene_origin{$cols[0]} = $best;
                        $gene_entity{$cols[0]} = "PMBL";
                    }
                    #print "$cols[0]: $best $cols[14],$gene_origin{$cols[0]}\n";
                }
            }else{
                $gene_origin{$cols[0]} = $cols[3];
                $gene_entity{$cols[0]} = "PMBL";
                #print "$cols[0]\tBIRTH: $cols[14]\n";

            }
            
        }else{
            if(!defined $gene_origin{$cols[0]}){
                $gene_origin{$cols[0]} = "Unknown";
                $gene_entity{$cols[0]} = "PMBL";
            }
            #$gene_entity_pub{$cols[0]}{"MCL"} = "Unknown";
        }
    }
    close ORIGINS;
    
}

sub check_md{
    my @genes_md = map /([^\/]+).md/, @md ;
    #print Dumper @genes_md;
    my %genes_md;
    for(@genes_md){
        $genes_md{$_}=1;
    }
    
    my $missing=0;
    my @missing;
    for my $g (keys %gene_tiers){
        unless(defined $genes_md{$g}){
            print "MISSING $g.md\n";
            $missing++;
            push @missing, $g;
        }
    }
    print "Missing $missing md files\n" if $missing;
    for(@missing){
        print "$_\n";
    }
    #die if $missing;
    
}
load_origins();
load_tiers();

#check_md();
#print Dumper %gene_tiers; die;
for my $g (sort keys %gene_entity_pub){
    unless(defined $gene_tiers{$g}){
        print "NO TIER FOR $g\n";
        
    }
}

print OUTFIRST "Gene\tYear\tCitekey\tEntity\tTier\n";
for my $g (sort keys %gene_origin){
    my $year;
    my $date = $gene_origin{$g};
    $date =~ s/[a-z]$//;
    $date =~ /(\d{4})$/;
    my $year = $1;
    unless($year){
        $year = "NA";
    }
    print OUTFIRST "$g\t$year\t$gene_origin{$g}\t$gene_entity{$g}\t$gene_tiers{$g}{$gene_entity{$g}}\n";
}

print OUTFULL "Gene\tYear\tCitekey\tEntity\tTier\n";

for my $g (sort keys %gene_entity_pub){
    for my $entity (keys %{$gene_entity_pub{$g}}){
        my $year;
        my $date = $gene_entity_pub{$g}{$entity};
        $date =~ s/[a-z]$//;
        $date =~ /(\d{4})$/;
        my $year = $1;
        unless($year){
            $year = "NA";
        }
        #$gene_entity_pub{$cols[0]}{"MCL"}
        unless(defined $gene_tiers{$g}{$entity}){
            die "Missing tier for $g in $entity $date\n";
        }
        print OUTFULL "$g\t$year\t$gene_entity_pub{$g}{$entity}\t$entity\t$gene_tiers{$g}{$entity}\n";
    }
    
}
close OUTFULL;


print Dumper %gene_refs_by_entity;
#die;
sub make_table_1{
    my $gene = shift;
    my @entities = sort keys %{$gene_tiers{$gene}};
    print "GENE: $gene\n";
    print Dumper $gene_tiers{$gene};
    my $table = "|Entity|Tier|Description|\n";
    $table.="|:------:|:----:|--------------------------------------|\n";

    for(@entities){
        #|![PMBL](images/icons/PMBL_tier1.png)|1|high-confidence PMBL/cHL/GZL gene[@mottokIntegrativeGenomicAnalysis2019b]|";

        my $t = $gene_tiers{$gene}{$_};
        print "Enity: $_; Tier: $t\n";
        my $alias = $_;
        if($_ eq "PMBL"){
            $alias = "PMBL/cHL/GZL";
        }  
        my $description = "|![$_](images/icons/$_\_tier$t.png)|$t|";
        if($t eq "1"){
            $description .= "high-confidence $alias gene";
        }else{
            $description .= "relevance in $alias not firmly established";
        }
        if(defined $gene_refs_by_entity{$gene}{$_}){
            my $cite = $gene_refs_by_entity{$gene}{$_};
            $description .= "[\@$cite]" unless $cite eq "";
        }
        $description .= "|\n";
        $table.="$description";
    }
    return($table);
}

sub make_table_2{
    my $gene = shift;
    #~/git/LLMPP/resources/curated/mutation_frequencies_gambl.tsv
    my @freq_lines;
    open FREQ, "resources/curated/mutation_frequencies_gambl.tsv" or die "$!\n";
    while(<FREQ>){
        chomp;
        my @c = split /\t/;
        if($c[0] eq $gene){
            push @freq_lines, $_;
        }
    }
    #my @entities = sort keys %{$gene_tiers{$gene}};
    print "GENE: $gene\n";
    print Dumper $gene_tiers{$gene};
    my @entities = ("BL","DLBCL","FL","MCL");
    my $table = "|Entity|source |frequency (%)|\n";
    $table.="|:------:|:----:|:----:|\n";
    my $counter=0;
    for my $ent (@entities){
        for my $line (@freq_lines){
            my @cols = split /\t/, $line;
            #my $thisent = $cols[4];
            if($cols[4] eq $ent){
                $table .= "|$ent|GAMBL $cols[5] |$cols[3] |\n";
            }
        }
    }
    return($table);
}
sub find_missing_md{
    my @missing;
    for my $g (@all_genes){
        my $md = "../LLMPP.wiki/$g.md";
        unless(-e $md){
            push @missing, $g;
        }
    }
    my $nm = @missing;
    print "missing MD files for $nm genes!\n";
    return @missing;
}


my @missing = find_missing_md();


if($history_only){
    die;
}

sub make_new_md{
    my $gene  = shift;
    my $genemd = "../LLMPP.wiki/$gene.md";
    
    my $md_temp = "scripts/gene_template.md";
    open MD_TEMP, $md_temp or die "$!\n";
    my @md_lines = <MD_TEMP>;
    #create Mermaid history figure
    # replace line MERMAID_HISTORY with this info
    my $mermaid = history_graph($gene);
    print "MERMAID:\n$mermaid\n";
    my $table1 = make_table_1($gene);
    #my $table2 = make_table_2($gene);
    print "$table1\n";
    open OUT, ">$genemd" or die "$!\n";
    
    for my $line(@md_lines){
        if($line =~ /incidence/){
            next;
        }
        $line =~ s/GENE_NAME/$gene/;
        $line =~ s/MERMAID_HISTORY/$mermaid/;
        $line =~ s/TABLE1/$table1/;
        $line =~ s/TABLE2//;
        print OUT $line;
    }
    close OUT;
    print "made MD file $genemd\n";
}

my $missing1 = shift(@missing);
for my $m (@missing){
   make_new_md($m);
}
die;

if($dont_update_md){
    die;
}


for my $md_file (@md){
    next if $md_file =~ /ashm/ || $md_file =~ /Home/ || $md_file =~ /tier/ || $md_file =~ /Footer/ || $md_file =~ /Side/;
    #print "$md_file\n";
    open MD, $md_file;
    my @lines = <MD>;
    my $has_origin = grep /ORIGIN/, @lines;
    $md_file =~ /\/([\w-]+).md/;
    my $gene = $1;
    next unless $gene eq "EBF1";
    #die;
    close MD;
    if($has_origin){
        #update if necessary
        my $origin = $gene_origin{$gene};
        #if(grep /$origin/, @lines){
        #    print "KEEP: $origin $gene\n";
        #}else{
            print "UPDATE $gene: $origin\n";
            open MD, ">$md_file";
            for(@lines){
                if(/ORIGIN/){
                    print MD "<!-- ORIGIN: $origin -->\n";
                }else{
                    print MD $_;
                }
            }
            
            close MD;
        #}

    }else{
        print "GENE: $gene\n";
        if(defined $gene_origin{$gene}){
            my $origin = $gene_origin{$gene};
            
            open MD, ">$md_file";
            for(@lines){
                print MD $_;
            }
            print MD "<!-- ORIGIN: $origin -->\n";
            close MD;
            
        }
        
        #die;
    }
    my @entities = keys %{$gene_entity_pub{$gene}};
    for my $entity(@entities){
        my $entity_pub = $gene_entity_pub{$gene}{$entity};
        if(grep /--\s$entity:\s$entity_pub/, @lines){
            print "KEEP ENTITY: $entity $entity_pub $gene\n";
        }elsif(grep /--\s$entity/, @lines){
            print "UPDATE ENTITY $entity $gene: $entity_pub\n";
            open MD, ">$md_file";
            for(@lines){
                if(/!--/ && /--\s$entity:\s/){
                    print MD "<!-- $entity: $entity_pub -->\n";
                }else{
                    print MD $_;
                }
            }
            close MD;
        }else{
            ## add for the first time for this entity
            open MD, ">>$md_file";
            print MD "<!-- $entity: $entity_pub -->\n";
            close MD;
        }
        print "$gene\n";
        print "<!-- $entity: $gene_entity_pub{$gene}{$entity} -->\n";
    }
}
