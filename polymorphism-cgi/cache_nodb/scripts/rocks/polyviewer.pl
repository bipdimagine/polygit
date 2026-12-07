#!/usr/bin/env perl
use strict;
use FindBin qw($RealBin);
use lib "$RealBin";
use Data::Dumper;
use lib "$RealBin/../../../../GenBo/lib/obj-nodb/";
use Getopt::Long;
use GBuffer;
use Sys::Hostname;
use autodie;
 my $host = hostname();



warn "*_*_*_*_*_".$host."*_*_*_*_*_";
#use Cache_Commons;

my $fork = 1;
my $force;
my ($project_name, $chr_name, $annot_version);
GetOptions(
	'fork=s'       => \$fork,
	'project=s'    => \$project_name,
	'chr=s'        => \$chr_name,
);
my $buffer = new GBuffer;
$buffer->vmtouch(1);
my $project = $buffer->newProjectCache( -name => $project_name );
my $chromosomes = $project->get_list_chromosomes($chr_name);

$project->preload_patients();
$project->buffer->dbh_deconnect();

#my $chr = $project->get_list_chromosomes($chr_name);


foreach my $chr (@$chromosomes){
	#my $fileout = $chr->lmdb_cache_dir()."/lmdb.ok";
		
	my $cmd1 = qq{$RealBin/update_vector_score.pl -project=$project_name -fork=$fork -chr=}.$chr->name;
	system("$cmd1");
	my $cmd2 = qq{$RealBin/update_hash_variant_chromosome.pl -project=$project_name -fork=$fork -chr=}.$chr->name;
	system("$cmd2  ");

}

exit(0);