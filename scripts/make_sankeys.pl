#!/usr/bin/env perl
use strict;
use Data::Dumper;
#my @entities = ("DLBCL","FL","BL","MCL","PMBL","MZL");
my @entities = ("DLBCL","FL","BL");

my %ref_methods;
my $make_pdfs = 1;
#open METHODS, "resources/curated/citations_methods.tsv" or die "$!\n";
open METHODS, "resources/curated/citations_details.tsv" or die "$!\n";
while(<METHODS>){
    my ($ref,$method) = split /\t/;
    $ref =~ s/\"//g;
    $method =~ s/\"//g;
    $ref_methods{$ref} = $method;
}
my $min_papers = 1;
my %skip;


sub make_entity_sankey{
    my $make_pdf = 1;
    my $make_svg = 1;
    my $name = shift;
    my $h = 700;
    for(@_){
        $h+=50;
    }

    my $num_ents = @_;
    my $filename = $name . "_sankey_all.md";
    open OUT, ">$filename" or die "$!\n";
    my $preamble = "```mermaid\n---\nconfig:\n";
    $preamble.= "  sankey:\n";
    $preamble .= "    showValues: false\n";
    $preamble .= "    linkColor: target\n";
    $preamble .= "    width: 800\n";
    $preamble .= "    height: $h\n";
    $preamble .= "    nodeAlignment: right\n";
    $preamble.="---\nsankey-beta\n";
    my $closer = "```\n";
    print OUT $preamble;
    for my $entity(@_){
        chomp(my @lines = `grep $entity resources/curated/gene_history_full.tsv | cut -f 3,4,5` );
        my %papers_each;

        my %papers_total;
        my %paper_auth;
        my %year_papers;
        for(@lines){
            chomp;
            my ($ref,$e,$tier) = split;
            #$ref is the full citekey
            next unless $e eq $entity;
            $papers_each{$ref}{$tier}++;
            $papers_total{$ref}++;
            $ref =~ /([a-z\-]+)/;
            my $auth = $1;
            $ref =~ /(\d{4})[a-z]*$/;
            my $year = $1;
            $paper_auth{$ref} = ucfirst($auth);
            $year_papers{$ref}=$year;
        }
        for my $paper (keys %papers_each){
            if($papers_total{$paper}< $min_papers){
                $skip{$paper}++;
                next;
            }
        
            for my $tier (sort keys %{$papers_each{$paper}}){
                if($num_ents == 1){
                    print OUT "$paper_auth{$paper} $year_papers{$paper}, Tier $tier, $papers_each{$paper}{$tier}\n";
                }else{
                    print OUT "$paper_auth{$paper} $year_papers{$paper}, Tier $tier $entity genes, $papers_each{$paper}{$tier}\n";
                }
                
            }
        }
        for my $paper (keys %papers_total){
            unless(defined $ref_methods{$paper}){
                die("missing methods for $paper\n")
            }
            my $meth = $ref_methods{$paper};
            if($papers_total{$paper}< $min_papers){
                $skip{$paper}++;
                next;
            }
            print  OUT "$entity genes, $entity-$meth, $papers_total{$paper}\n";
            print  OUT "$entity-$meth, $paper_auth{$paper} $year_papers{$paper}, $papers_total{$paper}\n";
        }
    }
    print OUT $closer;
    close OUT;
    if($make_pdf){
        my $pdf = $filename;
        $pdf =~ s/\.md/.pdf/;
        my $cmd = "mmdc  -c /Users/rmorin/git/LLMPP.wiki/config.json " .
        "-i $filename -o $pdf -w 800 -H $h";
        print("$cmd\n");
        system($cmd);
    }
    if($make_svg){
        my $svg = $filename;
        $svg =~ s/\.md/.svg/;
        my $cmd = "mmdc  -c /Users/rmorin/git/LLMPP.wiki/config.json " .
        "-i $filename -o $svg -w 800 -H $h";
        print("$cmd\n");
        system($cmd);
    }
}

make_entity_sankey("DLBCL","DLBCL");
make_entity_sankey("FL","FL");
make_entity_sankey("BL","BL");
#make_entity_sankey("DLBCL_FL_BL_MCL","DLBCL","FL","BL","MCL");
make_entity_sankey("DLBCL_FL_BL","DLBCL","FL","BL");
make_entity_sankey("DLBCL_FL","DLBCL","FL");
#make_entity_sankey("DLBCL_MZL_PMBL","DLBCL","MZL","PMBL");
#make_entity_sankey("DLBCL","DLBCL");
#make_entity_sankey("DLBCL_MZL_PMBL_FL_BL_MCL","DLBCL","FL","BL","MCL","MZL","PMBL");
#make_entity_sankey("PMBL","PMBL");
#make_entity_sankey("MZL","MZL");
#make_entity_sankey("MCL","MCL");
#if($make_pdfs){
#    for my $md (@md_files){
#        my $pdf = $md;
#        $pdf =~ s/\.md/.pdf/;
#        print "converting $md to PDF file $pdf\n";
#        my $cmd = "mmdc  -c /Users/rmorin/git/LLMPP.wiki/config.json " .
#         "-i $md -o $pdf -w 800 -H 1000";
#        print "$cmd\n";
#        system($cmd);
#    }
#}