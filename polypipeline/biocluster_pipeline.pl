#! /usr/bin/env perl
use strict;
use FindBin qw($Bin);
#use lib "/software/polyweb/poly-disk/poly-src/polygit/GenBo/lib/obj-nodb/";
use lib "$Bin/../GenBo/lib/obj-nodb/";
use lib "$Bin/../GenBo/lib/obj-nodb/packages";
use Data::Dumper;
use Getopt::Long;
use GBuffer;
use autodie qw(system);
use lib "$Bin/../polyutil";
use slurm;
use YAML qw(LoadFile);
use Term::ANSIColor qw(color colored);
 
my $arg_project_name;
my $pipeline_name;
my $patients_names;
my $fork = 64;

my $version;
my $force;
GetOptions(

	'project=s' => \$arg_project_name,
	'pipeline=s' => \$pipeline_name,
	'patients=s'	=> \$patients_names,
	'force=s' => \$force,
	'version=s' => \$version,
) or confess ("Error in command line arguments");

my $slurm = slurm->new();
my $jobs;
my $dir_pipeline_script = qq{$Bin/scripts/scripts_pipeline/};

my $nb=0;

my $jj;
foreach my $project_name (split(",",$arg_project_name)) {
	my $buffer = GBuffer->new();
	my $project = $buffer->newProject( -name => $project_name );
	my @patients = sort {$a->name cmp $b->name} @{ $project->get_only_list_patients($patients_names) };
	my $stforce;
	my $hids;
	my $yaml;
	if ($project->validation_db() eq "prenatome"){
			$yaml = "$Bin/scripts/config_pipeline/${pipeline_name}/prenatome.yaml";
			die("$yaml not found") unless -e $yaml;
	}
	elsif ($project->isGenome){
		$yaml = "$Bin/scripts/config_pipeline/${pipeline_name}/genome.yaml";
		die("$yaml not found") unless -e $yaml;
	}
	elsif ($project->isExome){
		$yaml = "$Bin/scripts/config_pipeline/${pipeline_name}/exome.yaml";
	}
	elsif ($project->isRnaseq){
		if ($pipeline_name eq 'revio') { #$project->isLongRead) {
			$yaml = "$Bin/scripts/config_pipeline/${pipeline_name}/kinnex.yaml";
#			$yaml = "$Bin/scripts/config_pipeline/${pipeline_name}/isoseq.yaml";
		}

		else {	#if ($project->sequencing_method eq 'paired-end') {
			$yaml = "$Bin/scripts/config_pipeline/${pipeline_name}/rnaseq.yaml";
		}
	}
	elsif (grep {/transcriptome_10X/} map {$_->name} @{$project->getCaptures}){
		$yaml = "$Bin/scripts/config_pipeline/${pipeline_name}/sc_kinnex.yaml";
	}
	elsif ($project->isDiagnostic){
		$yaml = "$Bin/scripts/config_pipeline/${pipeline_name}/capture.yaml";
	}
	else {
		die("only genome, exome or (sc)rnaseq for now " );
	}
	die('No yaml') unless (-f $yaml);
	
	
	my $config = LoadFile($yaml);
	my @steps = @{$config->{steps}};
	my @project_steps = ();
	@project_steps = @{$config->{project_steps}} if $config->{project_steps};
	
	my $scripts;
	if (-e "$Bin/scripts/config_pipeline/scripts_pipeline/scripts.yaml"){
		 $scripts =  LoadFile( "$Bin/scripts/config_pipeline/scripts_pipeline/scripts.yaml");
	}
	elsif (exists $config->{scripts}){
		 $scripts = delete $config->{scripts}
	}
	else {
		die("can't find scripts definition ");
	}
	
	my $run; 
	foreach my $patient (@patients) {
		
		my $patient_name = $patient->name();
		warn $patient_name;
		foreach my $step (@steps){
#			if ($force && -e $patient->getFileName($step)){
			if ($force) {
				warn 'force';
				my $out = $patient->getFileName($step);
				warn $out;
				if (-e $out){
					warn "unlink $out";
					if (-d $out) {
						system ("rm $out/* && rmdir $out");

					}
					else {
						unlink $out;
					}
				die("Can't remove $out") if -e $out;
				}
				else {
					print colored("\n => skip $step for $patient_name \n",'magenta');
				}
				
			}

			if (not -e $patient->getFileName($step)) {
				my $cmd = $dir_pipeline_script.$scripts->{$step}->{script}.qq{ -project=$project_name -patient=$patient_name -fork=$fork};#."&&  $Bin/bam2cram.pl -project=$project_name -patient=$patient_name -fork=$fork $stforce";
				$cmd .= qq{ -version=$version} if $version;
				my $hh ={cmd=>$cmd,name=>"${step}#".$project->name,type=>$patient->name,cpu=>$fork};
				if (exists $scripts->{$step}->{previous}){
					my $previous_string = $scripts->{$step}->{previous};
					foreach my $previous (split(",",$previous_string)) {
						if (exists $hids->{$previous}){
							push(@{$hh->{previous}}, $hids->{$previous}->{$patient->id});
						}
					}
				}
				else {
					print colored("\n => skip $step for $patient_name \n",'magenta');
				}
				
				warn Dumper $hh;
				my $id = $slurm->add_job($hh);
				$hids->{$step}->{$patient->id} = $id;
				#push(@{$hids->{$step}->{$patient->id}}, $id);
			}
		}

	}
	foreach my $step (@project_steps){
		warn $project->getFileName($step);
		if ($force) {
			warn 'force';
			my $out = $project->getFileName($step);
			warn $out;
			if (-e $out){
				warn "unlink $out";
				if (-d $out) {
					system ("rm $out/* && rmdir $out");

				}
				else {
					unlink $out;
				}
			die("Can't remove $out") if -e $out;
			}
			else {
				print colored("\n => skip $step for $project_name \n",'magenta');
			}
			
		}
		unless (-e $project->getFileName($step)  ){
			my $cmd = $dir_pipeline_script.$scripts->{$step}->{script}.qq{ -project=$project_name -fork=$fork $stforce};
			$cmd .= qq{ -version=$version} if $version;
			my $hh ={cmd=>$cmd,name=>"${step}#".$project->name,type=>$project->name,cpu=>$fork};
			if (exists $scripts->{$step}->{previous}) {
				my $previous = $scripts->{$step}->{previous};
				if (exists $hids->{$previous}) {
					foreach my $a  (values %{$hids->{$previous}}){
						#$hh->{previous}=$hids->{$previous}->{$patient->id};
						push(@{$hh->{previous}}, $a);
					}
				}
			}
			warn Dumper $hh;
			my $id = $slurm->add_job($hh);
			$hids->{$step}->{$project->id} = $id;
		}
	}
}
warn Dumper $slurm->{jobs};
unless ($slurm->{jobs}){
	print colored("\n *** Nothing to do... your carbon footprint thanks you ... ***\n",'green');
	exit(0);
}

$slurm->print_jobs();
$slurm->run_slurm;
