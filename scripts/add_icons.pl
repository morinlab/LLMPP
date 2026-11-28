#!/usr/bin/env perl
use strict;
use Data::Dumper;
my %gene_tiers;
my $dryrun = 0;
my $gene = $ARGV[0] || "ALL";
my @ordered_references; #oldest first
my %full_references;
my %reference_date;
my %gene_refs_by_entity;

open REFS, "resources/curated/citations_methods.tsv" or die "$!\n";
while(<REFS>){
    chomp;
    my @cols = split /\t/;
    my $citekey = $cols[0];
    my $date = $cols[2];
    my $full_reference = $cols[$#cols];
    $reference_date{$citekey} = $date;
    $full_references{$citekey} = $full_reference;
    push @ordered_references, $citekey;
}
chomp(my @md = `ls ~/git/LLMPP.wiki/*.md`);

sub history_graph{
    my $gene = shift;
    my %cites;
    my %ref_entity;
    for my $entity (keys %{$gene_refs_by_entity{$gene}}){
        if(defined $gene_refs_by_entity{$gene}{$entity}){
            my $cite = $gene_refs_by_entity{$gene}{$entity};
            $ref_entity{$cite} = $entity;
            print "$cite\t$gene\n";
            #if(defined $reference_date{$cite}){
                $cites{$cite}=1;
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
            #print "NO MATCH: $_\n";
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
        
    }
    return("");
}

sub add_refs{
    #return the skeleton references section if and only if there is no reference section
    my $gene = shift;
    my %cites;
    for my $entity (keys %{$gene_refs_by_entity{$gene}}){
        if(defined $gene_refs_by_entity{$gene}{$entity}){
            my $cite = $gene_refs_by_entity{$gene}{$entity};
            print "$cite\t$gene\n";
            #if(defined $reference_date{$cite}){
                $cites{$cite}=1;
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
            #print "NO MATCH: $_\n";
        }
    }
    my $reftext = "## References\n";
    if(@ordered){
        print "$gene\n";
        my $n = 1;
        for(@ordered){
            my $ref_detail = $full_references{$_};
            $ref_detail =~ s/\"//g;
            $ref_detail =~ s/\d+\./$n./;
            $reftext.= "$ref_detail\n";
            $n++;
        }
    }
    return($reftext);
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
        $gene_refs_by_entity{$gene}{"MZL"} = $citekey;
    }
    close MZL;
    open DLBCL, "resources/curated/dlbcl_genes.tsv" or die "$! DLBCL\n";
    while(<DLBCL>){
        chomp;
        next if /^Gene/;
        my @cols = split /\t/;
        my $gene = $cols[0];
        my $tier = $cols[6];
        my $citekey = $cols[11];
        $gene_tiers{$gene}{"DLBCL"} = $tier;
        $gene_refs_by_entity{$gene}{"DLBCL"} = $citekey;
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
        $gene_refs_by_entity{$gene}{"MCL"} = $citekey;
    }
    close MCL;
    open BL, "resources/curated/bl_genes.tsv" or die "$!\n";
    while(<BL>){
        chomp;
        next if /^Gene/;
        my @cols = split /\t/;
        my $gene = $cols[0];
        my $tier = $cols[3];
        my $citekey = $cols[4];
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
        my $tier = $cols[2];
        $gene_tiers{$gene}{"FL"} = $tier;
        my $citekey = $cols[9];
        $gene_refs_by_entity{$gene}{"FL"} = $citekey;
    }
    close FL;

}

sub update_table_lines{
    my $line = shift;
    my $gene = shift;
    print "GENE: $gene\nLINE:$line\n";
    my %allowed = ("DLBCL"=>1,"FL"=>1,"MZL"=>1,"BL"=>1,"MCL"=>1,"PMBL"=>1);
    unless($line=~ /\w+/){
        print "SKIP $line\n";
        return($line); #keep formatting lines as is
    }
    my $this_entity;
    if($line =~ /^\s*\|\s*(\w+)/){ #old format, missing link
        $this_entity = $1;
        print "$line\nMATCH HERE: $this_entity";
        unless(defined $allowed{$this_entity}){
            die "ERROR WITH ENTITY $this_entity\n";
        }
        unless(defined $gene_tiers{$gene}{$this_entity}){
            die "Cannot find the tier for $gene in $this_entity\n";
        }
        my $tier = $gene_tiers{$gene}{$this_entity};
        my $new = "![$this_entity](images/icons/$this_entity\_tier$tier.png)";
        $line =~ s/$this_entity/$new/;
        #check for citation
        
        return($line);
    }elsif($line =~ /(\w+)_tier\d.png\)\s*\|\s*\d-?a?\s*\|\s*[\w\s]+/){
        $this_entity = $1;
        my $thisref = $gene_refs_by_entity{$gene}{$this_entity};
        print "$this_entity\tREF: $thisref\n";
        if($thisref ne "Unknown" && $thisref ne "NA"){
            #is the reference there already?
            unless($line =~ /$thisref/){
                print "NEED TO UPDATE $thisref in:\n$line\n";
                $line =~ s/\|$/[\@$thisref]|/;
                print "$line\n";
                
            }
            
        }
        return($line);
        
    }else{
        return(-1);
    }
   
}

sub remove_notes{
    my @new;
    my %skip_lines;
    if($_[0]=~ /^\s*$/){
        $skip_lines{0}++;
    }
    for(my $i=0;$i<=$#_;$i++){
        if($_[$i] =~ /NOTE\]/){
            $skip_lines{$i}++;
            $skip_lines{$i+1}++;
        }
    }
    for(my $i=0;$i<=$#_;$i++){
        push @new, $_[$i] unless defined $skip_lines{$i};
    }
    return(@new);
}
sub add_missing_newlines{
    my @new;
    my %add_lines_before;
    for(my $i=1;$i<=$#_;$i++){
        #if($_[$i] =~ /^\#+\s+/ && ! $_[$i-1]=~ /^\s+$/){
        if($_[$i] =~ /^\#+\s+/ && ($_[$i-1] =~ /^[\`\#!\<]/ || $_[$i-1] =~ /[\>\.]\s*$/)){
            $add_lines_before{$i}++;

        }
    }
    for(my $i=0;$i<=$#_;$i++){
        if (defined $add_lines_before{$i}){
            push @new, "\n";
        }
        push @new, $_[$i];
    }
    return(@new);
}

sub confirm_metadata{
    my $found = grep /bibliography/, @_;
    my @meta_lines = ("---\n","bibliography: 'morinlab.bib'\n",
    "csl: 'NLM.csl'\n",
    "link-citations: true\n",
    "---\n");
    unless($found){
        @_ = (@meta_lines,@_);
    }
    return(@_);

}

sub cleanup_format{
    my @clean;
    @clean = confirm_metadata(@_);
    @clean = remove_notes(@clean);
    @clean = add_missing_newlines(@clean);
    for(@clean){
        s/\[image\]/[]/;
        if(/^\s\#\#\s.+/){
            s/^\s+//;
        }
    }
    return(@clean);
}
load_tiers();
#print Dumper %gene_tiers;
#print Dumper $gene_tiers{"ZC3H12A"}; die;
print Dumper %gene_refs_by_entity{"BCOR"};




for my $md_file(@md){
    unless($gene eq "ALL"){
        next unless $md_file =~ /$gene/;
    }
    
    $md_file =~ /\/([^\/]+)\.md/;
    my $gene = $1;
    print "FILE: $md_file\nGENE:$gene\n";
    if(!defined $gene_tiers{$gene}){
        print "No data on this gene? $gene $md_file\n";
        next;
    }
    open MD, $md_file or die "$! $md_file\n";
    my @MD_lines = <MD>;
    close MD;
    @MD_lines = cleanup_format(@MD_lines);
    my $has_mermaid = grep /mermaid/, @MD_lines;
    my $graph_lines;
    unless($has_mermaid){
        $graph_lines = history_graph($gene);
    }
    my $in_table = 0;
    my @new_lines;
    #check if any entities are missing
    #look for [$entity]
    my @add_lines;
    for my $entity (keys %{$gene_tiers{$gene}}){
        my $found = grep /\[$entity\]/, @MD_lines;
        unless($found){
            print "can't find $entity in $gene MD file\n";
            my $tier = $gene_tiers{$gene}{$entity};
            my $comment;
            my $description = $entity;
            if($entity eq "PMBL"){
                $description = "PMBL/cHL/GZL";
            }
            if($tier == 1){
                $comment = "high-confidence $description gene";
            }else{
                $comment = "relevance in $description not firmly established";
            }
            my $new = "|![$entity](images/icons/$entity\_tier$tier.png)|$tier|$comment|\n";
            push @add_lines, $new;
        }
    }

    for(@MD_lines){
        if(/Relevance\stier/){
           if($graph_lines){
                push @new_lines, $graph_lines;
            }
            #push @new_lines, $_;
        }
        if(/\|\s*Entity\s*\|\s*Tier/){
            print "MATCH: $_";
            $in_table = 1;
            push @new_lines, $_;
            next;
        }
        if($in_table){
            my $line = update_table_lines($_,$gene);
            if($line == -1){
                $in_table = 0;
                for my $add (@add_lines){
                    push @new_lines, $add;
                }
                push @new_lines, $_;
            }else{
                push @new_lines, $line;
            }
            #print "$line\n";
            
        }else{
            push @new_lines, $_;
        }
    }
    my $refs;
    my $found = grep /\sReferences/, @MD_lines;
    unless($found){
        print "ADDING REFS\n\n";
        $refs = add_refs($gene);
    }
    if($refs){
        push @new_lines, $refs;
    }
    unless($dryrun){
        open MD, ">$md_file" or die "$! $md_file\n";
        for(@new_lines){
            print MD;
        }
        close MD;
    }
    

}