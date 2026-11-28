#!/usr/bin/env perl
use strict;

chomp(my @all_md = `ls *.md`);

sub has_bad_refs{
    my $filename = shift;
    open F, $filename or die "";
    my $bad = 0;
    while(<F>){
        
        if(/(\S+[a-d]\])/){
            print "$1\n";
            $bad++;
        }
    }
    return($bad);
}

sub fix_bad_refs{
    my $filename = shift;
    open F, $filename or die "";
    my $bad = 0;
    chomp(my @lines = <F>);
    close(F);
    open O, ">$filename";
    for (@lines){   
        my $out; 
        if(/\[((\S+)[a-d]\])/){
            print "$1\n$2\n";
            $out = $_;
            my $new = $2 . "]";
            $out =~ s/$1/$new/;
        }else{
            $out = $_;
        }
        print O "$out\n";
    }
    close O;
}

for my $md_file (@all_md){
    if(has_bad_refs($md_file)){
        print("fix? $md_file y/n\n");
        chomp(my $answer = <STDIN>);
        if($answer eq "y"){
            print "YES!\n";
            fix_bad_refs($md_file);
        }else{
            print "SKIP $md_file\n";
        }
    }
}