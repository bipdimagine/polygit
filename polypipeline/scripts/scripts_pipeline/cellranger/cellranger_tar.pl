#!/usr/bin/env perl

use strict;
use FindBin qw($Bin);
use lib "$Bin/../../../../GenBo/lib/";
use lib "$Bin/../../../../GenBo/lib/GenBoDB";
use lib "$Bin/../../../../GenBo/lib/obj-nodb/";
use lib "$Bin/../../../packages";
use Getopt::Long;
use Data::Dumper;
use IO::Prompt;
use GBuffer;
use GenBoProject;
use Carp;
use autodie qw(system open);


my $projectName;
my $patients_name;
my $create_bam;
my $multi;
my $all_vdj;
my $archive_name;
my $version;
my $no_exec;
my $force;

GetOptions(
	'project=s'				=> \$projectName,
	'patients=s'			=> \$patients_name,
	'create_bam!'			=> \$create_bam,
	'multi|flex'			=> \$multi,
	'all_vdj'				=> \$all_vdj,
	'out|archive_name=s'	=> \$archive_name,
	'version=s'				=> \$version,
	'no_exec'				=> \$no_exec,
	'force'					=> \$force,
) || confess("Error in command line arguments\n");

die("--project argument is mandatory") unless ($projectName);

my $buffer = GBuffer->new();
my $project = $buffer->newProject( -name => $projectName , -version => $version);
my $patients = $project->getPatients($patients_name);
@$patients = sort {$a->name cmp $b->name} @$patients;
my @patient_names = map {$_->name} @$patients;
my $run = $project->getRun();
my $type = $run->infosRun->{method};
$multi = 1 if (grep {$_->getSampleProfile =~ /flex$/} @$patients);
my $dir = $project->getCountingDir('cellranger');
$dir = $project->getCountingDir('spaceranger') if ($type eq 'spatial');
warn $dir;

my @groups = map {$_->somatic_group()} @$patients;
my @pools = map {$_->family()} @$patients;;

if ($archive_name) {
#	$archive_name = $dir.$archive_name;
	$archive_name .= '.tar.gz' unless ($archive_name =~ /\.tar\.gz$/);
}
else {
	$archive_name = "$projectName.tar.gz";
}

if (-e $dir.$archive_name and !$no_exec) {
	if ($force) {
		unlink $archive_name;
	}
	else {
		system("ls -lh $dir$archive_name");	
		die("archive '$archive_name' already exists") unless (prompt("archive '$dir$archive_name' already exists. Overwrite ?  (y/n) ", -yes_no));
	}
}

my $tar_cmd = "cd $dir && tar -cvzf $archive_name ";
if ($type eq 'spatial') {
	$tar_cmd .= join(' ',map {$_->name} @$patients).' ';
}
elsif ($multi) {
	$tar_cmd .= "*/*/web_summary.html  */qc_report.html ";
	$tar_cmd .= "*/*/sample_cloupe.cloupe */*/sample_*_bc_matrix.h5 " if (grep (! /vdj/i, @groups));
	$tar_cmd .= "*/*/vdj_*/vloupe.vloupe " if (grep (/vdj/i, @groups) and not $all_vdj);
	$tar_cmd .= "*/*/vdj_* " if ($all_vdj and grep (/vdj/i, @groups));
	$tar_cmd .= "*/*/possorted_bam.bam* " if ($create_bam and $create_bam ne 'false');
}
else {
	$tar_cmd .= "*/web_summary.html ";
	$tar_cmd .= "*/cloupe.cloupe */*_bc_matrix.h5 " if (grep (! /vdj|atac/i, @groups));
	$tar_cmd .= "*VDJ*/* " if ($all_vdj and grep (/vdj/i, @groups) and grep (/VDJ/, @patient_names));
	$tar_cmd .= "*vdj*/* " if ($all_vdj and grep (/vdj/i, @groups) and grep (/vdj/, @patient_names));
	$tar_cmd .= "*/vloupe.vloupe */all_contig_annotations.* */clonotypes.csv */consensus_annotations.csv */filtered_contig_annotations.csv */vloupe.vloupe " if (grep (/vdj/i, @groups) and not $all_vdj);
	$tar_cmd .= "*/possorted_*bam.bam* " if ($create_bam and $create_bam ne 'false');
	$tar_cmd .= "*/fragments.tsv.gz* */peak_annotation.tsv */singlecell.csv " if (grep {/ATAC/i} @groups);
	# scRNAseq: GEX (+ADT): cloupe.cloupe, web_summary.html, filtered and raw_feature_bc_matrix
	#			VDJ: vloupe.vloupe, web_summary.html
	# scATAseq : cloupe.cloupe, web_summary.html, filtered and raw_peak_bc_matrix, possibly filtered_tf_bc_matrix, fragments.tsv.gz, peak_annotation.tsv
}

warn $tar_cmd;
unless ($no_exec){
	my $exit = system ($tar_cmd);
	die("Error while making the archive") if ($exit or ! -e $dir.$archive_name);
	print "\t------------------------------------------\n";
#	print "\tlink to send to the users : \n";
#	print "\twww.polyweb.fr/NGS/$projectName/$projectName.tar.gz \n";
	print "\tArchive to send to the users : \n";
	print "\t$dir$archive_name\t(".format_size(-s $dir.$archive_name).")\n";
	print "\t------------------------------------------\n\n";
}



sub format_size {
    my ($bits) = @_;
    
    return "0 B" if $bits == 0;
    
    my @units = ('B', 'KB', 'MB', 'GB', 'TB', 'PB', 'EB');
    my $unit_index = 0;
    my $size = $bits;
    
    while ($size >= 1024 && $unit_index < $#units) {
        $size /= 1024;
        $unit_index++;
    }
    
    # Formater avec une précision adaptée
    if ($size == int($size)) {
        return sprintf("%d%s", $size, $units[$unit_index]);
    } else {
        return sprintf("%.1f%s", $size, $units[$unit_index]);
    }
}

