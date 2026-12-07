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
use lib "$Bin/packages/";
use cache_utility;

 
my $arg_project_name;
my $pipeline_name;
my $patients_names;
my $fork = 24;

my $version;
my $force;
my $yes;
my $clean;
GetOptions(
	'project=s' => \$arg_project_name,
	'pipeline=s' => \$pipeline_name,
	'patients=s'	=> \$patients_names,
	'yes=s' => \$yes,
	'clean=s' => \$clean,
) or confess ("Error in command line arguments");

my $slurm = slurm->new();
my $jobs;
my $dir_root = qq{$Bin/..};

my $nb=0;
my $jj;
my $config;
my $hids;

my $yaml_scripts ="$Bin/scripts/config_pipeline/cache/scripts.yaml";
my $yaml_directories = "$Bin/scripts/config_pipeline/cache/directories.yaml";
my $scripts =  LoadFile($yaml_scripts);
my $directories =  LoadFile($yaml_directories);

foreach my $project_name (split(",",$arg_project_name)) {
	cache_utility::clean($project_name,$yes) if $clean;
	cache_utility::check_version($project_name,$yes);
	cache_utility::control_patients($project_name,$yes);
}
foreach my $project_name (split(",",$arg_project_name)) {
	my $buffer = GBuffer->new();
	my $project = $buffer->newProject( -name => $project_name );
	my @patients = sort {$a->name cmp $b->name} @{ $project->get_only_list_patients($patients_names) };
	my $stforce;
	 $hids = {};
	
	
	my $name_yaml = "panel";
	
	if ($project->isGenome){
		$name_yaml = "genome";
	}
	elsif ($project->isExome){
		$name_yaml = "exome";
	}
	my $yaml =   "$Bin/scripts/config_pipeline/cache/${name_yaml}.yaml";
	die("No yaml ${yaml}") unless (-f $yaml);
	
	$config = LoadFile($yaml);
	
	 
	if (exists $config->{chromosomes_steps}){
		foreach my $chr (@{$project->getChromosomes}){
			foreach my $step (@{$config->{chromosomes_steps}}){
					my $name = $chr->name;
					add_job($step,$chr,"-chr=${name} -fork=24",24);
			}
		}
	}
	if (exists $config->{dude_steps}){
		my $step =  $config->{dude_steps}->{project}->[0];
		my $name = $project->name;
		add_job($step,$project,"-patient=${name} -fork=24",24);
		foreach my $patient (@{$project->getPatients}){
				foreach my $step (@{$config->{dude_steps}->{patient}}){
					#my $out = $patient->getFileName($step);
						my $name = $patient->name;
						add_job($step,$patient,"-patient=${name} -fork=24",24);
				}
		}
	}
	
#project_steps
	
	foreach my $step (@{$config->{project_steps}}){
				add_job($step,$project," -fork=24",24);
	}
	
}
$slurm->print_jobs();
$slurm->run_slurm;
	
sub add_job {
	my ($step,$obj,$option,$cpu) = @_;
	my $project =  $obj->project;
	my $project_name = $obj->project->name;
	my $name = $obj->name;
	my $file = $project->getCacheTracking."$step.${name}.ok";
	
	if (-e $file){
		print colored("\n => skip $step for $name  : $project_name \n",'magenta');
		return;
	}
	my $ndir = $scripts->{$step}->{directory};
	my $dd = $dir_root.$directories->{$ndir};
	warn Dumper $scripts;
	warn $dd;
	warn Dumper $scripts unless exists $scripts->{$step}->{script};
	
	die() unless exists $scripts->{$step}->{script};
	die($dd.$scripts->{$step}->{script}) unless -f $dd.$scripts->{$step}->{script};
	my $cmd = $dd.$scripts->{$step}->{script}.qq{ -project=$project_name ${option}} ." && touch $file";
	my $hh ={cmd=>$cmd,name=>"${step}#".$project->name,type=>$obj->name,cpu=>$cpu};
					if (exists $scripts->{$step}->{previous}){
					my $previous_string = $scripts->{$step}->{previous};
					foreach my $previous (split(",",$previous_string)) {
						if (exists $hids->{$previous}->{$obj->id}){
							if ($previous =~ /chrom/){
								$hh->{previous} = $hids->{$previous}->{$obj->id};
							}
							else {
									push(@{$hh->{previous}}, $hids->{$previous}->{$obj->id});
							}
						
							
								
						}
						
					}
					
					#die() unless $hh->{previous};
				}
			
				my $id = $slurm->add_job($hh);
				$hids->{$step}->{$obj->id} = $id;
				if ($obj->isChromosome){
					push(@{$hids->{$step."_chromosomes"}->{$project->id}}, $id);
				}
				if ($obj->isPatient){
					push(@{$hids->{$step."__patients"}->{$project->id}}, $id);
				}
}
	
	

