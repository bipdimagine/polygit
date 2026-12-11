#!/usr/bin/env perl
use FindBin qw($Bin);
use strict;
use FindBin qw($Bin);
use lib "$Bin/../../../../GenBo/lib/obj-nodb/";
use lib "$Bin/../../../packages/";
use  File::Temp;
use Data::Dumper;
use Getopt::Long;
use Carp;
use GBuffer;
use colored;
use Storable qw(store retrieve freeze);
use Term::ANSIColor;
use threads;
use Thread::Queue;
use Set::IntSpan::Fast::XS;
 use IPC::Open2;
 use List::MoreUtils qw(natatime);
 
 my $project_name;
my $final_vcf;
my $log_file;
my $patient_name;
my $fork;

GetOptions(
	'project=s'   => \$project_name,
	"log=s" =>\$log_file,
	"vcf=s" => \$final_vcf,
	"patient=s"=>\$patient_name,
	"fork=s" =>\$fork,
);
my $date = `date`;
chomp($date);

my $buffer = GBuffer->new();
my $project = $buffer->newProject( -name => $project_name );
my $gene_name = "RNU7-1";
#my $gene = $project->newGene($gene_name);
my $patient = $project->getPatient($patient_name);
my $bcftools = $buffer->software("bcftools");
my $bgzip = $buffer->software("bgzip");
my $tabix = $buffer->software("tabix");
my $dir_gvcf_out= $project->getCallingPipelineDir($patient->name.".".$gene_name.".deepvariant");

my $bed = $dir_gvcf_out."/".$patient->name.".bed";
my $chromosome = $project->getChromosome(12);
my $gene = $project->newGene("RNU4-2");
warn $gene->start;
open (BED , ">".$bed);
	#if ($project->genome_version_generic =~ /HG38/){
	#print BED $chromosome->fasta_name."\t7052929	7053091\n";
	#print BED $project->getChromosome(15)->fasta_name()."\t32718089\t32718621\n";
	foreach my $gname ("RNU4-2","RNU4ATAC","RMRP") {
		my $gene = $project->newGene($gname);
		print BED $gene->getChromosome->fasta_name()."\t".($gene->start-50)."\t".($gene->end+50)."\n";
		warn $gene->getChromosome->fasta_name()."\t".($gene->start-50)."\t".($gene->end+50)."\n";
	}
#	my $gene = $project->newGene("RNU4-2");
#	
#	my $gene = $project->newGene("RNU_ATAC");
#	print BED $project->getChromosome(2)->fasta_name()."\t".(121530880-50)."\t".(121531009+50)."\n";#RNU_ATAC
#	my $gene = $project->newGene("RMRP");
#	print BED $project->getChromosome(9)->fasta_name()."\t".(35657750-50)."\t".(35658019+50)."\n"; #RMRP
	
	#}
	#elsif ($project->genome_version_generic =~ /HG38/) {
	#chr12:120729562-120729706
	#RNU4ATAC : chr2:122288456-122288585
	#chr9:35657747-35658016

	#print BED $project->getChromosome(12)->fasta_name()."\t".(120729562-50)."\t".(120729706+50)."\n";#RNU4-2
	#print BED $project->getChromosome(2)->fasta_name()."\t".(122288456-50)."\t".(122288585+50)."\n";#RNU_ATAC
	#print BED $project->getChromosome(9)->fasta_name()."\t".(35657747-50)."\t".(35658016+50)."\n"; #RMRP
	#}
#	else {die($project->genome_version_generic)};
#	die();
	#print BED $gene->getChromosome->fasta_name."\t".$gene->start."\t".$gene->end."\n";
close(BED);
warn $bed;
my $ref               = $project->genomeFasta();
my $bam                 = $patient->getBamFile();
my $vcf_out = $dir_gvcf_out."/".$patient->name.".deep.vcf.gz";
my $dir_gvcf_tmp = $dir_gvcf_out."/tmp.".time;

mkdir $dir_gvcf_tmp;
my $cmd;

 $cmd = qq{exec_singularity.sh deepvariant.sif /opt/deepvariant/bin/run_deepvariant  --num_shards=5 --model_type=WES --ref=$ref --reads=$bam --regions=$bed --output_vcf=$vcf_out};

system($cmd);
die() unless -e $vcf_out;
my $vcf = $patient->getVariationsFileName("deepvariant-rnu");

my $cmd2 =qq{bcftools view  $vcf_out -o $vcf -O z && tabix -f -p vcf $vcf};
warn $cmd2;
system($cmd2);

die() unless -e $vcf.".tbi";
warn $vcf;