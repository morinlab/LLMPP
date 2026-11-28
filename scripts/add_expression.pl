#!/usr/bin/env perl
use strict;

chomp(my @md = `ls ~/git/LLMPP.wiki/*.md`);

for my $md_file (@md){
    next if $md_file =~ /ashm/ || $md_file =~ /Home/ || $md_file =~ /tier/ || $md_file =~ /Footer/ || $md_file =~ /Side/;
    print "$md_file\n";
    open MD, $md_file;
    my @lines = <MD>;
    my $has_exp = grep /by_pathology/, @lines;
    $md_file =~ /\/([\w-]+).md/;
    my $gene = $1;
    close MD;
    if(!$has_exp){
        #print "GENE: $1\n";
        my $exp_file = "images/gene_expression/$gene\_by_pathology.svg";
        print "$exp_file\n";
        open MD, ">$md_file";
        for(@lines){
            print MD $_;
        }
        print MD "## $gene Expression\n";
        print MD "![image]($exp_file)\n";
        close MD;
        #die;
    }
}