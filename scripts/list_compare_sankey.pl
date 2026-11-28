#!/usr/bin/env perl
use strict;
use Data::Dumper;
my %gene_tiers;
my %gene_tiers_detailed;
my %gene_refs_by_entity;

sub load_tiers{
    open DLBCL, "resources/curated/dlbcl_genes_with_mutation_frequencies.tsv" or die "$! DLBCL\n";
    while(<DLBCL>){
        chomp;
        next if /^Gene/;
        
        my @cols = split /\t/;
        my $gene = $cols[0];
        my $tier = $cols[6];
        my $type = $cols[7];
        my $citekey = $cols[11];
        print "$gene\tDLBCL\t$tier\t$tier$type\n";
        $gene_tiers{$gene}{"DLBCL"} = $tier;
        $gene_tiers_detailed{$gene}{"DLBCL"} = "$tier$type";
        
        $gene_refs_by_entity{$gene}{"DLBCL"} = $citekey;
    }
    close DLBCL;
    open MCL, "resources/curated/mcl_genes.tsv" or die "$!\n";
    while(<MCL>){
        chomp;
        next if /^Gene/;
        my @cols = split /\t/;
        my $gene = $cols[0];
        my $tier = $cols[2];
        
        $gene_tiers{$gene}{"MCL"} = $tier;
        $gene_tiers_detailed{$gene}{"MCL"} = $tier;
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
        my $type = $cols[2];
        my $tier = $cols[3];
        my $citekey = $cols[4];
        $gene_tiers_detailed{$gene}{"BL"} = "$tier$type";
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
        my $type = $cols[2];
        $gene_tiers{$gene}{"FL"} = $tier;
        $gene_tiers_detailed{$gene}{"FL"} = "$tier$type";
        my $citekey = $cols[9];
        $gene_refs_by_entity{$gene}{"FL"} = $citekey;
    }
    close FL;

}

load_tiers();
my %tier_sums;
my %tier_detailed_sums;
for my $gene (keys %gene_tiers_detailed){
    for my $entity (keys %{$gene_tiers_detailed{$gene}}){
        $tier_sums{$entity}{$gene_tiers{$gene}{$entity}}++;
        $tier_detailed_sums{$entity}{$gene_tiers_detailed{$gene}{$entity}}++;
    }
}
print Dumper %tier_detailed_sums;