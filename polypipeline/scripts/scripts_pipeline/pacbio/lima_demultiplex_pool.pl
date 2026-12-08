#!/usr/bin/env perl
use FindBin qw($Bin);
use strict;
use lib "$Bin/../../../../GenBo/lib/obj-nodb/";
use lib "$Bin/../../../packages/";
use GBuffer; 
use Data::Dumper;
use Getopt::Long;
use Carp;
use Term::ANSIColor;
use Text::CSV qw( csv );
use File::Basename;
use colored; 
use Text::Table;
use Statistics::Descriptive;
use IO::Prompt;
use autodie qw(system open);
use Parallel::ForkManager;

my $project_name;
my $patients_name;
my $bc_fasta;
my $cpu = 10;
my $force;
my $no_exec;

GetOptions(
	'project=s'		=> \$project_name,
	'patients=s'	=> \$patients_name,
	'bc|barcodes=s'	=> \$bc_fasta,
	'fork|cpu=i'	=> \$cpu,
	'force'			=> \$force,
	'no_exec'		=> \$no_exec,
);


my $buffer = GBuffer->new();
my $project = $buffer->newProject( -name => $project_name );
my $patients = $project->get_only_list_patients($patients_name);
die("No patient in project $project_name") unless ($patients);
@$patients = sort {$a->name cmp $b->name} @$patients;

unless (-f $bc_fasta) {
	$bc_fasta = $patients->[0]->getSequencesDirectory() . 'bc.fasta';
	my $sp = $patients->[0]->getRun->sample_sheet;
	if ($sp) {
		$sp =~ s/;/,/g;	
		open(my $SP,">$bc_fasta") or confess("Can't open '$bc_fasta': $!");
		print {$SP} $sp;
		close ($SP);
	}
	else {
		confess ("No barcodes fasta file given in -bc or in database");
	}
}
warn 'bc_fasta: '.$bc_fasta;

my $ubams;
map {$ubams->{$_->barcode} = $_->uBams_revio} @$patients;
warn Dumper $ubams;

#my $barcodes;
#foreach my $pat (@$patients) {
#	my $bc_commun = $pat->barcode;
#	my $all_bc_fa = $ubams->{$pat->barcode} =~ s/hifi_reads\/(\w+)\.hifi_reads\.$bc_commun\.bam$/metadata\/$1.barcodes.fasta/r; # s/hifi_reads/metadata/r =~ s/(\w+)\.hifi_reads\.$bc_commun\.bam$/$1.barcodes.fasta/r
#	$barcodes->{$pat->barcode} = $all_bc_fa;
#	confess("'$all_bc_fa' does not exists") unless (-f $all_bc_fa);
#}

my $cmd;
foreach my $bc_commun (keys %$ubams) {
	warn $bc_commun;
	my @patients_bc = grep {$_->barcode eq $bc_commun} @$patients;
	warn join(', ', map {$_->name} @patients_bc);
	
	my $input_bam;
	if (scalar $ubams->{$bc_commun} == 1) {
		$input_bam = $ubams->{$bc_commun}->[0];
	}
	elsif (scalar $ubams->{$bc_commun} > 1) {
		my $merged_bam = $project->getAlignmentPipelineDir("lima_$bc_commun")."${bc_commun}_merged.bam";
		my $cmd_merge = "samtools merge --write-index -f -o $merged_bam -@ $cpu ".join(" ",@{$ubams->{$bc_commun}});
		warn $cmd_merge;
		$cmd->{$bc_commun} = $cmd_merge. ' && ';
		$input_bam = $merged_bam;
	}
	warn 'input: '.$input_bam;
	
	my $dir_ubam = $patients_bc[0]->getSequencesDirectory();
	my $dirout = $project->getAlignmentPipelineDir("lima_$bc_commun");
	my $out_bam = $dirout . basename($input_bam);
	warn 'output: '.$out_bam;
	
	my $aoa;
	push(@$aoa, ['Barcodes','Bio Sample']);
	my $list_bc2;
	foreach my $pat (@patients_bc) {
		my $name = $pat->name;
		my $bc2 = $pat->barcode2;
		confess ("No BC2 to use to demultiplex '$name' from $bc_commun.") unless $bc2;
		push(@$aoa, [$bc2.'--'.$bc2, $name]);
		$list_bc2->{$bc2} ++;
	}
	confess("More than 1 sample with the same BC2:\n" . Dumper $list_bc2) if (grep {$_ > 1} keys %$list_bc2);
	my $biosample_csv = $dirout.'biosamples_names.csv';
	csv (in => $aoa, out => $biosample_csv, sep_char=> ',');
	warn 'biosample-csv: '.$biosample_csv;
	
#	my $all_bc_fa = $barcodes->{$bc_commun};
#	my $out_fasta = $dirout."barcodes_pool_$bc_commun.fasta";
#	open(my $in_fh,  '<', $all_bc_fa) or confess("Can't open '$all_bc_fa': $!");
#	open(my $out_fh, '>', $bc_fasta) or confess("Can't open '$bc_fasta': $!");
#	while (my $line = <$in_fh>) {
#	    if ($line =~ /^>(\S+)/) {
#		    print $out_fh $line if (exists $list_bc2->{$1});
#	    }
#	}
#	close($in_fh);
#	close($out_fh);
	
	$cmd->{$bc_commun} .= qq{run_singularity.sh lima-isoseq.sif lima --split-named --hifi-preset SYMMETRIC --biosample-csv $biosample_csv $input_bam $bc_fasta $out_bam };
	warn 'cmd: '.$cmd->{$bc_commun};
	
}

my $all_cmd = join("\n", values %$cmd);
warn $all_cmd;
sleep(5);
#die("\nbye") if (prompt("Please check the barcodes fasta files (it's in dev).\nTap any key to continue, 'q' to quit.", -w=>'q', -e=>'', -1));
system("echo -E \"$all_cmd\" | run_cluster.pl -cpu $cpu") unless ($no_exec);



# Demultiplex stats
my $tb = Text::Table->new( (colored::stabilo("blue", "Sample" , 1), colored::stabilo("blue", "BC" , 1),  "# Reads", 'Expected') );
my @rows = ();
foreach my $bc_commun (keys %$cmd) {
	
	my $input_bam = $ubams->{$bc_commun}->[0];
	my $dirout = $project->getAlignmentPipelineDir("lima_$bc_commun");
	my $out_bam = $dirout . basename($input_bam);
	my $lima_counts = $out_bam =~ s/bam$/lima.counts/r;
	#confess("ERROR demultiplex:\n $cmd\n$!") unless -e $lima_counts;
	unless(-f $lima_counts) {
		warn "ERROR demultiplex $bc_commun: no '$lima_counts'$!";
		next;
	}
	
	my $aoh = csv (in => $lima_counts, headers => "auto", filter => "not_empty", sep_char => "\t"); 
	my $demux_stats;
	foreach my $line (@$aoh){
		# IdxFirst	IdxCombined	IdxFirstNamed	IdxCombinedNamed	Counts	MeanScore
		my $idx = $line->{'IdxFirstNamed'};
		confess ("'IdxCombinedNamed' different from 'IdxFirstNamed': $idx vs ".$line->{'IdxCombinedNamed'}." in $lima_counts") unless ($idx eq $line->{'IdxCombinedNamed'});
		$demux_stats->{$idx} += $line->{'Counts'};
	}
	my $stat = Statistics::Descriptive::Full->new();
	$stat->add_data(values %$demux_stats);
	my $mean = $stat->mean();
	my $sd = $stat->standard_deviation();
	foreach my $idx (sort keys %$demux_stats) {
		my @pat = grep {$_->barcode eq $bc_commun and $_->barcode2 eq $idx} @$patients;
		confess ("More than 1 sample with BC '$idx' and BC pool '$bc_commun: ".scalar @pat." found:\n".join("\n", map {$_->name."\t".$_->barcode."\t".$_->barcode2} @pat)) if (scalar @pat > 1);
		confess ("No sample with BC '$idx' and BC pool '$bc_commun'") if (scalar @pat < 1);
		my $name = $pat[0]->name;
		my $expected_reads = 0;
		$expected_reads = $pat[0]->getExpectedReads;
		my @row;
		push( @row, colored::stabilo("blue",$name,1), colored::stabilo("blue",$idx,1) );
		my $color;
		if ($demux_stats->{$idx} < 1000000){
			$color = 'red';
		}
		elsif ($expected_reads) {
			if ($demux_stats->{$idx} <= 0.9*$expected_reads or $demux_stats->{$idx} > 2*$expected_reads){
				$color = 'red';
			}
			elsif ($demux_stats->{$idx} <= $expected_reads or $demux_stats->{$idx} > 1.5*$expected_reads){
				$color = 'yellow';
			}
		}
		elsif (abs( $demux_stats->{$idx} - $mean ) > 3*$sd){
			$color = 'red';
		}
		elsif (abs( $demux_stats->{$idx} - $mean ) > $sd){
			$color = 'yellow';
		}
		else {
			$color = 'green';
		}
		push( @row, colored::stabilo( $color, $demux_stats->{$idx} =~ s/\B(?=(\d{3})+(?!\d))/ /gr, 1 ) ) ;
		push( @row, colored::stabilo( $color, $expected_reads =~ s/\B(?=(\d{3})+(?!\d))/ /gr, 1 ) ) ;
		push(@rows,\@row);
	}	
}
$tb->load(@rows);
print "\n----- Demultiplex Stats : -----\n";	
print $tb;
print "\n------------------------------------\n";



# Copy demultiplexed ubams
my $pm = new Parallel::ForkManager(5);
foreach my $pat (@$patients) {
	my $pid = $pm->start and next;
	my $name = $pat->name;
	my $bc1 = $pat->barcode;
	my $bc2 = $pat->barcode2;
	my $input_bam = $ubams->{$bc1}->[0];
	my $fastq_dir = $pat->getSequencesDirectory() ;
	my $out_bam = $project->getAlignmentPipelineDir("lima_$bc1") . basename($input_bam);
	my $pat_bam = $out_bam =~ s/bam$/$bc2--$bc2.bam/r;
	my $lima_counts = $out_bam =~ s/bam$/lima.counts/r;
	my $cp = "rsync -a $pat_bam $fastq_dir$name.bam && rsync -a $pat_bam.pbi $fastq_dir$name.bam.pbi && rsync -a $lima_counts $fastq_dir";
	warn "rsync $fastq_dir$name.bam";
	system ($cp) unless ($no_exec);
	$pm->finish;
}
$pm->wait_all_children();


