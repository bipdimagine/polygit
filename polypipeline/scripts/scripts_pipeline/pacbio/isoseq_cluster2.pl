#! /usr/bin/env perl
use FindBin qw($Bin);
use strict;
use lib "$Bin/../../../../GenBo/lib/obj-nodb/";
use lib "$Bin/../../packages/";
use Data::Dumper;
use GBuffer; 
use Getopt::Long;
use Carp;
use autodie qw(system open);


my $project_name;
#my $patient_name;
my $force;
my $fork = 0;
GetOptions(
	'project=s'	=> \$project_name,
#	'patient=s'	=> \$patient_name,
	'fork=i'	=> \$fork,
	'force'		=> \$force,
) || confess("Error in command line arguments\n");

die("Error: -project is mandatory") unless ($project_name);
#die("Error: -patient is mandatory") unless ($patient_name);

my $buffer			= GBuffer->new();
my $project			= $buffer->newProject( -name => $project_name );
my $patients		= $project->getPatients();
my $fofn 			= $project->getAlignmentPipelineDir('isoseq_refine') . $project->name.'.flnc.fofn';
open(my $fh, '>', $fofn);
foreach my $pat (@$patients) {
	my $flnc_bam = $project->getAlignmentPipelineDir('isoseq_refine') . $pat->name.'.flnc.bam';
	confess ("Error: Input bam for patient ".$pat->name." not found: $flnc_bam") unless (-f $flnc_bam);
	print {$fh} $flnc_bam."\n";
}
close ($fh);

my $dir_out			= $project->getAlignmentPipelineDir('isoseq_cluster2');
my $bam_out			= $dir_out . $project->name.'.clustered.bam';
my $annotated_bam	= $dir_out . $project->name.'.clustered.annotated.bam';

if (-e  $bam_out){
	if ($force){
		unlink $bam_out;
		unlink $bam_out.'pbi';
		unlink $annotated_bam if (-f $annotated_bam);
		unlink $annotated_bam.'pbi' if (-f $annotated_bam.'pbi');
	}
	else {
		warn "Already done: $bam_out";
		exit(0);
	}
}


my $cmd = qq{cd $dir_out && exec_singularity.sh lima-isoseq.sif isoseq cluster2 --singletons --write-bam $annotated_bam $fofn $bam_out -j $fork && mv $annotated_bam $bam_out };
print $cmd."\n";
system($cmd);
die("Error running isoseq cluster2: no output '$bam_out'") unless -e $bam_out;

exit(0);
