#!/usr/bin/env perl

use FindBin qw($Bin);
use lib "$Bin/../GenBo";
use lib "$Bin/../GenBo/lib/obj-nodb";
use strict;
use warnings;
use Data::Dumper;
use Carp;
use GBuffer;
use JSON::XS; 
use CGI qw/:standard :html3/;


my $project_name;
my $patient_name;
my $fork = 10;
my $force;

my $cgi = new CGI();
my $buffer = GBuffer->new();

my $project_name = $cgi->param("project");
my $force = $cgi->param("force");

my $project = $buffer->newProject( -name => $project_name );
my $out =  $project->getVariationsDir("crispressoWGS");
my $json_file = $out."/offtarget.json";
unlink $json_file if $force;
warn  $json_file;

if (-e $json_file){


open(my $fh, "<", $json_file)

    or die "Impossible d'ouvrir $json_file : $!";

local $/;

my $json = <$fh>;

close($fh);

print $cgi->header(

    -type => 'application/json',

    -charset => 'utf-8'

);
 print $json;
 exit(0);
 
}



my $json_file_annot = $project->project_path()."/crispor.json";
my $annot;
warn $json_file_annot;
if (-e $json_file_annot){
open my $fh, '<', $json_file_annot or die $!;
 $annot = decode_json(do { local $/; <$fh> });
close $fh;
warn Dumper $annot;
}
#  --flexiguide_seq GCTGAACTTTTATGTCTCTA --flexiguide_homology 80
my $crispresso = "exec_singularity.sh crispresso2.sif  CRISPRessoWGS";
#my $bam = $patient->getAlignmentFile();
my $ref               = $project->genomeFasta();
my $bed = $project->project_path()."/crispresso.bed";


open (BED ,"$bed");
my $dejavu;
#my $controls = {1825=>1 , 1629=>1,1827=>1};

while (my $line = <BED>){
	chomp ($line);
	my ($chr,$start,$end,$pname,@a ) = split(" ",$line);
	next if $chr =~ /chrU/;
	next if $chr =~ /GL/;
	
	$pname =~ s/:/_/;
	my ($c1,$p2) = split("_",$pname);
	my ($s1,$e1) = split("-",$p2);
	my $sid = $c1.$s1.$e1;
	# ./CRISPRessoWGS_on_1623/CRISPResso_on_chr18_21612650-21612672/Alleles_frequency_table.zip
	foreach my $p (@{$project->getPatients}){
		my $patient_name = $p->name;
	my $alleles = $out."/CRISPRessoWGS_on_${patient_name}/CRISPResso_on_${pname}/Alleles_frequency_table.zip";
	
	my @lres= `zgrep -wE \'MODIFIED|UNMODIFIED\' $alleles`;
	warn "zgrep -wE \'MODIFIED|UNMODIFIED\' $alleles";
	chomp(@lres);
	if (scalar(@lres)>1) {
		#warn Dumper @res;
		#
		my $dp = 0;
		foreach my $line (@lres){
		my @res = split(" ",$line);	
		if ($res[3] eq "UNMODIFIED"){
			
			$dp = $res[7];
			last;
		}
		}
		
		foreach my $line (@lres){
		my @res = split(" ",$line);	
		if ($res[3] eq "UNMODIFIED"){
			next;
		}
		warn "coucou :  $sid" unless exists $annot->{$sid};
		my $a1 = $res[0];
		my $a2 = $res[1];
		
		
		if( $annot->{$sid}->{strand} eq "-"){
		 $a1= BioTools::complement_sequence($res[0]);
		
		 $a2 =  BioTools::complement_sequence($res[1]);
		}
	
		if ($s1 == 47190140){
			warn $line;
			warn $a1."\n".$a2;
		}
		#$dejavu->{$res[1]}->{nb} ++;
		my $oth = scalar(@lres) -1 ;
		my ($ref,$seq) = align($a2,$a1);
		$dejavu->{$seq}->{chr} =$chr;
		$dejavu->{$seq}->{id} =$pname;
		$dejavu->{$seq}->{start} =$s1;
		$dejavu->{$seq}->{end} =$e1;
		$dejavu->{$seq}->{reference} =$ref;
		$dejavu->{$seq}->{sequence} = $seq;
		$dejavu->{$seq}->{del} = $res[4];
		$dejavu->{$seq}->{ins} = $res[5];
		$dejavu->{$seq}->{sub} = $res[6];
		$dejavu->{$seq}->{sid} = $sid;
		
		my $m = int($res[8]*10);
		$m /= 10;
		$dejavu->{$seq}->{patients}->{$patient_name} = $res[7]."/$dp $oth (".$m."%)";
		$dejavu->{$seq}->{other_alleles} += $oth ;
		#warn join("\t",$chr,$start,$end,$res[0],$res[1],$res[6],$res[7],$res[8])."\n";
		}
		
	}
	}
}

close(BED);
my $controls;
 map { $controls->{$_->name}++ } grep {!($_->isIll)} @{$project->getPatients};;
my @patients =  map { $_->name } grep {$_->isIll} @{$project->getPatients};
my @patients =  map { $_->name }  @{$project->getPatients};

#my @patients =  map { $_->name }  @{$project->getPatients};
my @rows;
#KO 1637 , 1628,1826,1824 
#HE 1323 1833 1624 
#CONTROL: 1825 1629 1827 
my $Gdel;
foreach my $d (sort { $a->{chr} cmp $b->{chr} ||  $a->{start} cmp $b->{start}} values %$dejavu) {
	my $key = $d->{sequence};
   # my $d = $dejavu->{$key};

    my @patient_values;
	 my $nbp ;
	 my $co;
	 
	 my $ref = $d->{reference}."";
	 my $stretch = stretch($d->{reference},$key);
	# warn "#-----# ".$stretch if ($d->{reference} eq "GAGGGTTCAATGACACTGGGGACAGCAAGTCCGGACTGGAGGGA");
	#warn $stretch;
	#warn Dumper $d if $stretch > 0;
	#$stretch = 0;	
	
	if  ($stretch > 0) {
		warn "#+++-----#" if ($d->{reference} eq "GAGGGTTCAATGACACTGGGGACAGCAAGTCCGGACTGGAGGGA");
		#warn $d->{reference}."\n".$key;
			foreach my $c (keys %$controls){
				$Gdel->{control} ++ if exists $d->{patients}->{$c};
				#$Gdel->{no_control} ++ unless exists $d->{patients}->{$c};
			}
			  foreach my $p (@patients) {
		
        		if (exists $d->{patients}->{$p}) {
					$Gdel->{sample} ++;# if exists $d->{patients}->{$c};
					#$Gdel->{no_control} ++ unless exists $d->{patients}->{$c};
					}
				}
			
			$Gdel->{total} ++ ;#if exists $d->{patients}->{$c};
			
		#	next;
		
	}
	 warn "#-----#" if ($d->{reference} eq "GAGGGTTCAATGACACTGGGGACAGCAAGTCCGGACTGGAGGGA");
	 
	 
	# filtres present chez les controles 
	my $in_control = 0 ;
	
	 foreach my $c (keys %$controls){
			$in_control ++ if exists $d->{patients}->{$c};
		}
		#next if $co;
	my @names;	
    foreach my $p (@patients) {
		push(@names,$p);
        if (exists $d->{patients}->{$p}) {
            push @patient_values, $d->{patients}->{$p};
            $nbp++;
        }
        else {
            push @patient_values, '-';
        }
    }
	
	#else {
	#	next;
	#}
 
 	my ($diff,$ct,$ag) = diff($ref,$key);
 	if ($ct ==0 or $ag == 0){
 		#next if $diff > ($d->{sub}+$d->{del}+$d->{ins} +2);
 		#next if $diff > 3;
 	}
 	if ($d->{start} == 133446253){
		diff($ref,$key,1);
		warn $diff." ".($d->{sub}+$d->{del}+$d->{ins});
		warn $ref;
		warn $key;
		
	}
		if ( $diff == 1 && $ct == 1) {
			$ct =1;
		}
		else {
			$d->{sub} += $ct;
			$ct = 0;
		}
		if ( $diff == 1 && $ag == 1) {
			$ag =1;
		}
		else {
			$d->{sub} += $ag;
			$ag = 0;
		}
		if  ($stretch > 0 && $ct ==0) {
		#	next;
		}
 	#next if ($diff+2) > $d->{sub}+$d->{del}+$d->{ins};
 	my $quality = 0;
 	my $crispor = $annot->{$d->{chr}.$d->{start}.$d->{end}};
 	$quality = 1 if $diff > 2 ;
 	 warn $quality ." ".$diff if $key eq "GGGCCTGCGGCCTCCGTGGGAACTGCAGGTCTGGGTCCTCTGTG";
 	 warn $quality ." ".$diff;
 #	$quality = 1 if $d->{other_alleles} > 5;
    push @rows, {
        chr         => $d->{chr},
        start       => $d->{start},
        end         => $d->{end},
        nb_sample   => $nbp,
        patients    => \@patient_values,
        reference   => $ref,
        sequence    => $key,
        sub    => $d->{sub},
        del    => $d->{del},
        ins    => $d->{ins},
        stretch => $stretch,
        diff => $crispor->{diff},
        score1 => $crispor->{score1},
        score2 => $crispor->{score2},
        ct => $ct,
        ag =>  $ag,
        quality => $quality,
        in_control => $in_control,
        annotations => $annot->{$d->{chr}.$d->{start}.$d->{end}}->{annot} // '',
        grna => $annot->{$d->{chr}.$d->{start}.$d->{end}}->{grna} // '',
        genome => lc($project->genome_version_generic),
        strand =>  $annot->{$d->{chr}.$d->{start}.$d->{end}}->{strand},
        samples => join(",",@names),
    };
}
warn Dumper @patients;


my $data = {
    patients => \@patients,
    rows     => \@rows,
};

open(my $fh, ">", $json_file)

    or die "Impossible d'ouvrir $json_file : $!";

print $fh encode_json($data);

warn "OK ";
sub align {
	my ($ref,$seq,$debug) = @_ ;
	$ref =~ s/-//g;
	$seq =~ s/-//g;
	my (@res) = `needleman_wunsch --printfasta  $ref $seq`;
	chomp(@res);
 	return ($res[0],$res[1]);
}


sub stretch {
my ($ref,$seq,$debug) = @_ ;
$debug = 1 if $ref eq "GAGGGTTCAATGACACTGGGGACAGCAAGTCCGGACTGGAGGGA";
warn $ref."\n".$seq if $debug;
my $stretch = 0;
for my $i (3 .. length($ref)-1) {
	 my $r = substr($ref, $i, 1);
    my $s = substr($seq, $i, 1);
    if ($s eq "-" && $r ne "-") {
		my %t;
		
		for(my $j = $i-2; $j<=$i; $j++){
				my $a1 = substr($ref, $j, 1);
				warn $a1 if $debug;
				$t{$a1} ++;
			}
			warn Dumper %t if $debug;
			if (scalar (keys %t) == 1){
				$stretch ++;
			}
		}
}
warn "====> ".$stretch if $debug;
return $stretch;
}

sub diff {
my ($ref,$seq,$debug) = @_ ;
my ($mismatch, $del, $ins) = (0, 0, 0);
my ($del_events, $ins_events,$sub_events) = (0, 0,0);
my ($in_del, $in_ins,$in_sub) = (0, 0,0);
my $CT = 0;
my $AG =  0;
for my $i (0 .. length($ref)-1) {

    my $r = substr($ref, $i, 1);
    my $s = substr($seq, $i, 1);
	
    if ($r eq "-" && $s ne "-") {
        $ins++;
        $ins_events++ unless $in_ins;
        $in_ins = 1;
        $in_del = 0;
        $in_sub = 0;
    }
    elsif ($s eq "-" && $r ne "-") {
        $del++;
        $del_events++ unless $in_del;
        $in_del = 1;
        $in_ins = 0;
        $in_sub = 0;
        
    }
    elsif ($r eq "C" && $s eq "T" or $r eq "G" && $s eq "A"){
		$CT ++
	}
	 elsif ($r eq "A" && $s eq "G" or $r eq "T" && $s eq "C"){
		$AG ++
	}
    elsif ($r ne $s) {
        $mismatch++;
        $sub_events ++ unless $in_sub;
        $in_del = 0;
        $in_ins = 0;
        $in_sub = 1;
       
    }
    else {
        $in_del = 0;
        $in_ins = 0;
        $in_sub = 0;
    }
}
if($debug){
print "Mismatch : $mismatch $sub_events \n";
print "Deletion bases : $del (events: $del_events)\n";
print "Insertion bases : $ins (events: $ins_events)\n";
}
return ($del_events+$ins_events+$sub_events+$CT+$AG,$CT,$AG);

	
}
#
#print join("\t","chr","start","end","nb_sample",@patients,"reference","sequence","annotations")."\n";
#for my $key (keys %$dejavu){
#	print $dejavu->{$key}->{chr}."\t".$dejavu->{$key}->{start}."\t".$dejavu->{$key}->{end}."\t".$dejavu->{$key}->{nb}."\t";
#	my @t;
#	foreach my $p (@patients){
#		unless( exists $dejavu->{$key}->{patients}->{$p}){
#			push(@t,'-');
#			next;
#		}
#		push(@t,$dejavu->{$key}->{patients}->{$p});
#	}
#	print join("\t",@t,$dejavu->{$key}->{reference},$key,$annot->{$dejavu->{$key}->{chr}.$dejavu->{$key}->{start}.$dejavu->{$key}->{end}})."\n";
#	
#}