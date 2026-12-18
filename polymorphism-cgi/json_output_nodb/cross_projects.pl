#!/usr/bin/perl
# permet de renvoyer petit a petit les print et non pas de tout mettre en buffer et tout sortir a la fin du script
$|=1;
use CGI qw/:standard :html3/;

use strict;
use Data::Dumper;
use FindBin qw($Bin);
use lib "$Bin/../GenBo";
use lib "$Bin/../GenBo/lib/obj-nodb";
use lib "$Bin/../GenBo/lib/obj-nodb/packages";
use lib "$Bin/../packages/export";
use lib "$Bin/../packages/layout";
use lib "$Bin/../packages/validation_variation"; 
use lib "$Bin/../cache_nodb/scripts/";
use lib "$Bin/../polydejavu/";

use GBuffer;
use export_data;
use JSON;
use VcfMerge;
use GenBoNoSql;
use Set::IntervalTree;
use Spreadsheet::WriteExcel;
use Compress::Snappy;
use Storable qw(store retrieve freeze dclone thaw);
use POSIX qw(strftime);
use CGI::Session;
use html; 
use Carp;
use Cache_Commons;
use QueryVectorFilter;
use IO::Handle;
use dejavu_variants;

require "$Bin/../GenBo/lib/obj-nodb/packages/cache/polydiag/update_variant_editor.pm";
require "$Bin/../GenBo/lib/obj-nodb/packages/cache/polydiag/update.pm";

my $io = IO::Handle->new();
$io->autoflush(1);

my $cgi = new CGI();
my $project_name_1 = $cgi->param('project_1');
my $patient_name_1 = $cgi->param('patient_1');
my $project_name_2 = $cgi->param('project_2');
my $patient_name_2 = $cgi->param('patient_2');
my $gene_name = $cgi->param('gene');
my $use_genome = $cgi->param('use_genome');

my $max_dejavu = 9999;
my $max_dejavu_ho = 9999;

my $h_proj_pat_tocheck;
my $dejavu_variants = new dejavu_variants();
my ($project_parquet_1) = get_parquet_project_file($project_name_1);
die("\n\nERROR: parquet file not found for project $project_name_1. Die.") if not $project_parquet_1;
my ($project_parquet_2) = get_parquet_project_file($project_name_2);
die("\n\nERROR: parquet file not found for project $project_name_2. Die.") if not $project_parquet_2;

get_patients_infos($project_name_1);
get_patients_infos($project_name_2);
$h_proj_pat_tocheck->{$dejavu_variants->hash_users_projects->{$project_name_1}->{id}} = $patient_name_1;
$h_proj_pat_tocheck->{$dejavu_variants->hash_users_projects->{$project_name_2}->{id}} = $patient_name_2;

my $sql_parquets = "read_parquet(['$project_parquet_1', '$project_parquet_2'])";
my $sql_pos = get_sql_positions($project_name_1, $gene_name);

my $sql = "
	PRAGMA threads=8;
	WITH base AS ( 
	    SELECT * FROM $sql_parquets 
	    WHERE $sql_pos
	)
	SELECT
		chr38,chr19,project,pos38,pos19,allele,max_ratio,max_dp,transmissions,he,ho,patients,dp_ratios,
	    SUM(he) OVER (PARTITION BY chr38, pos38, allele) AS sum_he,
	    SUM(ho) OVER (PARTITION BY chr38, pos38, allele) AS sum_ho
	FROM base;
";


my $h_search;
my $buffer = new GBuffer;
my ($project_tmp, $chr_tmp, $gene_tmp, $no_gnomad);
my $duckdb = $buffer->software('duckdb');
open(my $fh, "-|", "$duckdb -csv -c \"$sql\"") or die "duckdb failed";
while (my $line = <$fh>) {
    chomp $line;
    my ($this_chr38,$this_chr19,$project_id,$this_pos38,$this_pos19,$allele,$max_ratio,$max_dp,$transmissions,$he,$ho,$patients,$dp_ratios,$sum_he,$sum_ho) = split(/,/, $line);
    next if $project_id eq 'project';
    my ($this_chr, $this_pos);
    if (lc($use_genome) eq 'hg19') {
    	$this_chr = $this_chr19;
    	$this_pos = $this_pos19;
    }
    elsif (lc($use_genome) eq 'hg38') {
    	$this_chr = $this_chr38;
    	$this_pos = $this_pos38;
    }
    else {
    	die;
    }
    if (not $project_tmp) {
	    $project_tmp = get_random_project($buffer, $use_genome);
		$chr_tmp = $project_tmp->getChromosome($this_chr);
		$gene_tmp = $project_tmp->newGene($gene_name);
		$no_gnomad = $chr_tmp->rocksdb('gnomad');
    }
    my $rocksid;
    
    my $cmd_remm = "tabix /data-pure/public-data/repository/HG38/remm/0.4/file/ReMM.v0.4.hg38.tsv.gz chr$this_chr38:$this_pos38-$this_pos38";
    my $res_remm = `$cmd_remm`;
    my ($chr_remm, $pos_remm, $res_score_remm) = split(' ',$res_remm);
    my $score_remm = '-';
    if ($chr_remm eq 'chr'.$this_chr38 and $pos_remm == $this_pos38) {
    	$score_remm = $res_score_remm;
    }
    
    
    if ($allele eq 'A' or $allele eq 'T' or $allele eq 'C' or $allele eq 'G') {
    	$rocksid = sprintf("%010d", $this_pos).'!'.$allele;
    	my $var_id = $chr_tmp->transform_rocksid_to_varid($rocksid);
	   	$h_search->{$rocksid}->{$project_id} = undef;
	   	$h_search->{$rocksid}->{he} += $he;
	   	$h_search->{$rocksid}->{ho} += $ho;
	   	$h_search->{$rocksid}->{max_dp} = $max_dp;
	   	$h_search->{$rocksid}->{$project_id.'-he'} = $he;
	   	$h_search->{$rocksid}->{$project_id.'-patients'} = $patients;
	   	$h_search->{$rocksid}->{$project_id.'-dp_ratios'} = $dp_ratios;
		my $h_gad = $no_gnomad->value($rocksid);
		$h_search->{$rocksid}->{gnomad_ac} = $h_gad->{ac};
		$h_search->{$rocksid}->{gnomad_ho} = $h_gad->{ho};
    	$h_search->{$rocksid}->{remm} = $score_remm;
		$h_search->{$rocksid}->{positions} = '<nobr><b>HG19</b> '.$this_chr19.'-'.$this_pos19.'</nobr><br><nobr><b>HG38</b> '.$this_chr38.'-'.$this_pos38.'</nobr>';
		$h_search->{$rocksid}->{id} = '<nobr><b>'.uc($use_genome).'</b> '.$var_id.'</nobr>';
		my $var = $project_tmp->_newVariant($var_id);
		eval {
			$h_search->{$rocksid}->{consequence} = $var->variationTypeInterface();
			$h_search->{$rocksid}->{cadd} = $var->cadd_score();
			$h_search->{$rocksid}->{promoterAI} = '-';
	    	$h_search->{$rocksid}->{spliceAI} = '-';
	    	my @lSpliceAi;
	    	my $hSpliceAI = $var->spliceAI_score($gene_tmp);
	    	if ($hSpliceAI) {
		    	foreach my $cat (sort keys %{$hSpliceAI}) {
		    		push(@lSpliceAi, $cat.':'.$hSpliceAI->{$cat}) if ($hSpliceAI->{$cat} != 0);
		    	}
		    	$h_search->{$rocksid}->{spliceAI} = join(', ', @lSpliceAi) if scalar(@lSpliceAi) > 0;
	    	}
			foreach my $tr_id (keys %{$var->promoterAI()}) {
				$h_search->{$rocksid}->{promoterAI} = $var->promoterAI->{$tr_id}->{score};
			}
		};
		if ($@) { $h_search->{$rocksid}->{consequence} = '-'; }
    }
    else {
    	my $h_dv = $project_tmp->getChromosome($this_chr)->rocks_dejavu->dejavu_interval(($this_pos-1), ($this_pos+1));
    	foreach my $rocksid (keys %$h_dv) {
    		next if not exists $h_dv->{$rocksid}->{$project_id};
    		my $var_id = $chr_tmp->transform_rocksid_to_varid($rocksid);
    		$h_search->{$rocksid}->{id} = '<nobr><b>'.uc($use_genome).'</b> '.$var_id.'</nobr>';
    		$h_search->{$rocksid}->{$project_id} = undef;
	    	$h_search->{$rocksid}->{he} += $he;
	    	$h_search->{$rocksid}->{ho} += $ho;
			$h_search->{$rocksid}->{max_dp} = $max_dp;
	   		$h_search->{$rocksid}->{$project_id.'-he'} = $he;
		   	$h_search->{$rocksid}->{$project_id.'-patients'} = $patients;
		   	$h_search->{$rocksid}->{$project_id.'-dp_ratios'} = $dp_ratios;
			my $h_gad = $no_gnomad->value($rocksid);
			$h_search->{$rocksid}->{gnomad_ac} = $h_gad->{ac};
			$h_search->{$rocksid}->{gnomad_ho} = $h_gad->{ho};
    		$h_search->{$rocksid}->{remm} = $score_remm;
			$h_search->{$rocksid}->{positions} = '<nobr><b>HG19</b> '.$this_chr19.'-'.$this_pos19.'</nobr><br><nobr><b>HG38</b> '.$this_chr38.'-'.$this_pos38.'</nobr>';
			$h_search->{$rocksid}->{id} = '<nobr><b>'.uc($use_genome).'</b> '.$var_id.'</nobr>';
			my $var = $project_tmp->_newVariant($var_id);
			eval {
				$h_search->{$rocksid}->{consequence} = $var->variationTypeInterface();
				$h_search->{$rocksid}->{cadd} = $var->cadd_score();
		    	my @lSpliceAi;
		    	$h_search->{$rocksid}->{spliceAI} = '-';
				$h_search->{$rocksid}->{promoterAI} = '-';
		    	my $hSpliceAI = $var->spliceAI_score($gene_tmp);
		    	if ($hSpliceAI) {
			    	foreach my $cat (sort keys %{$hSpliceAI}) {
			    		push(@lSpliceAi, $cat.':'.$hSpliceAI->{$cat}) if ($hSpliceAI->{$cat} != 0);
			    	}
		    		$h_search->{$rocksid}->{spliceAI} = join(', ', @lSpliceAi) if scalar(@lSpliceAi) > 0;
		    	}
				foreach my $tr_id (keys %{$var->promoterAI()}) {
					$h_search->{$rocksid}->{promoterAI} = $var->promoterAI->{$tr_id}->{score};
				}
		    	
			};
			if ($@) { $h_search->{$rocksid}->{consequence} = '-'; }
    	}
    }
}
close($fh);
$duckdb = undef;
$project_tmp = undef;
$chr_tmp = undef;
$no_gnomad = undef;

my $h_found;
foreach my $rocks_id (sort (keys %{$h_search})) {
	foreach my $project_id (keys %{$h_proj_pat_tocheck}) {
		next if not exists $h_search->{$rocks_id}->{$project_id};
		my $project_name = $dejavu_variants->hash_users_projects->{$project_id};
		my $duck_he = $h_search->{$rocks_id}->{$project_id.'-he'};
		my $duck_patients = $h_search->{$rocks_id}->{$project_id.'-patients'};
		my $duck_ratios = $h_search->{$rocks_id}->{$project_id.'-dp_ratios'};
		my $h_res_pat = $dejavu_variants->get_table_project_patients_infos($project_name, $duck_he, $duck_patients, $duck_ratios);
		my $check_patname = $h_proj_pat_tocheck->{$project_id};
		if (exists $h_res_pat->{$check_patname}) {
			$h_found->{$rocks_id}->{is_common} = undef;
			$h_found->{$rocks_id}->{id} = $h_search->{$rocks_id}->{id};
			$h_found->{$rocks_id}->{positions} = $h_search->{$rocks_id}->{positions};
			$h_found->{$rocks_id}->{he} = $h_search->{$rocks_id}->{he};
			$h_found->{$rocks_id}->{ho} = $h_search->{$rocks_id}->{ho};
			$h_found->{$rocks_id}->{gnomad_ac} = $h_search->{$rocks_id}->{gnomad_ac};
			$h_found->{$rocks_id}->{gnomad_ho} = $h_search->{$rocks_id}->{gnomad_ho};
			$h_found->{$rocks_id}->{cadd} = $h_search->{$rocks_id}->{cadd};
			$h_found->{$rocks_id}->{remm} = $h_search->{$rocks_id}->{remm};
			$h_found->{$rocks_id}->{promoterAI} = $h_search->{$rocks_id}->{promoterAI};
			$h_found->{$rocks_id}->{spliceAI} = $h_search->{$rocks_id}->{spliceAI};
			$h_found->{$rocks_id}->{consequence} = $h_search->{$rocks_id}->{consequence};
			$h_found->{$rocks_id}->{patients_details}->{$project_name} = $h_res_pat->{$check_patname};
			if (scalar keys %{$h_found->{$rocks_id}->{patients_details}} == 2) {
				$h_found->{$rocks_id}->{is_common} = 1;
			}
		}
	}
}


my $hres;
foreach my $rocks_id (sort keys %{$h_found}) {
	my $h;
	$h->{rocksid} = $rocks_id;
	$h->{id} = $h_found->{$rocks_id}->{id};
	$h->{positions} = $h_found->{$rocks_id}->{positions};
	$h->{is_common} = $h_found->{$rocks_id}->{is_common};
	$h->{samples_he} = $h_found->{$rocks_id}->{he};
	$h->{samples_ho} = $h_found->{$rocks_id}->{ho};
	$h->{gnomad_ac} = $h_found->{$rocks_id}->{gnomad_ac};
	$h->{gnomad_ho} = $h_found->{$rocks_id}->{gnomad_ho};
	$h->{cadd} = $h_found->{$rocks_id}->{cadd};
	$h->{remm} = $h_found->{$rocks_id}->{remm};
	$h->{promoterAI} = $h_found->{$rocks_id}->{promoterAI};
	$h->{spliceAI} = $h_found->{$rocks_id}->{spliceAI};
	$h->{consequence} = $h_found->{$rocks_id}->{consequence};
	if (exists $h_found->{$rocks_id}->{patients_details}->{$project_name_1}) {
		my $h1 = $h;
		$h1->{heho} = $h_found->{$rocks_id}->{patients_details}->{$project_name_1}->{heho};
		$h1->{ratio} = $h_found->{$rocks_id}->{patients_details}->{$project_name_1}->{ratio}.'%';
		$h1->{model} = $h_found->{$rocks_id}->{patients_details}->{$project_name_1}->{model};
		push(@{$hres->{tab1}}, $h1);
	}
	if (exists $h_found->{$rocks_id}->{patients_details}->{$project_name_2}) {
		my $h2 = $h;
		$h2->{heho} = $h_found->{$rocks_id}->{patients_details}->{$project_name_2}->{heho};
		$h2->{ratio} = $h_found->{$rocks_id}->{patients_details}->{$project_name_2}->{ratio}.'%';
		$h2->{model} = $h_found->{$rocks_id}->{patients_details}->{$project_name_2}->{model};
		push(@{$hres->{tab2}}, $h2);
	}
}

my $h_out;
$h_out->{html_table_1} = create_table('table_1', $hres->{tab1});
$h_out->{html_table_2} = create_table('table_2', $hres->{tab2});

my $json_encode = encode_json $h_out;
print "Access-Control-Allow-Origin: *\n";
print "Access-Control-Allow-Methods: GET, POST, OPTIONS\n";
print "Access-Control-Allow-Headers: Content-Type\n";
print "Content-type: application/json; charset=utf-8\n";
print "\n";
print $json_encode;
exit(0);


sub create_table {
	my ($table_id, $list_results) = @_;
	my $out;
	$out .= qq{<table loading="lazy" id='$table_id' data-filter-control='true' data-virtual-scroll="true" data-toggle="table" data-show-extended-pagination="false" data-cache="false" data-pagination-loop="true" data-pagination-v-align="bottom" data-pagination-h-align="left" data-pagination-pre-text="Previous" data-pagination-next-text="Next" data-pagination="true" data-page-size="10" data-page-list="[5, 10, 20]" data-resizable='true' class='table table-striped table-borderless table-bootstraptable' style='font-size:11px;width:100%;border:solid 1px black;'>};
	$out .= "<thead><tr style='background-color:aliceblue;color:black'>";
	$out .= qq{<th data-field="1" data-sortable="true" data-filter-control="select">Common</th>};
	$out .= qq{<th data-field="2" data-sortable="true" data-filter-control="input" data-filter-control-placeholder="">Positions</th>};
	$out .= qq{<th data-field="3" data-sortable="true" data-filter-control="input" data-filter-control-placeholder="">Var ID</th>};
	$out .= qq{<th data-field="4" data-sortable="true" data-filter-control="select">He / Ho</th>};
	$out .= qq{<th data-field="15" data-sortable="true">REMM</th>};
	$out .= qq{<th data-field="5" data-sortable="true">gAC</th>};
	$out .= qq{<th data-field="6" data-sortable="true">gHo</th>};
	$out .= qq{<th data-field="12" data-sortable="true">CADD</th>};
	$out .= qq{<th data-field="13" data-sortable="true">PromoterAI</th>};
	$out .= qq{<th data-field="14" data-sortable="true">SpliceAI</th>};
	$out .= qq{<th data-field="7" data-sortable="true">DV</th>};
	$out .= qq{<th data-field="8" data-sortable="true">DV Ho</th>};
	$out .= qq{<th data-field="9">Ratio</th>};
	$out .= qq{<th data-field="10" data-sortable="true" data-filter-control="select">Consequence</th>};
	$out .= qq{<th data-field="11" data-sortable="true" data-filter-control="select">Model</th>};
	$out .= "</tr></thead>";
	$out .= "<tbody>";
	
	foreach my $h (@$list_results) {
		$out .= "<tr>";
		if ($h->{is_common}) { $out .= "<td>Yes</td>"; }
		else { $out .= "<td>No</td>"; }
		$out .= "<td>".$h->{positions}."</td>";
		$out .= "<td>".$h->{id}."</td>";
		$out .= "<td>".$h->{heho}."</td>";
		$out .= "<td>".$h->{remm}."</td>";
		$out .= "<td>".$h->{gnomad_ac}."</td>";
		$out .= "<td>".$h->{gnomad_ho}."</td>";
		$out .= "<td>".$h->{cadd}."</td>";
		$out .= "<td>".$h->{promoterAI}."</td>";
		$out .= "<td>".$h->{spliceAI}."</td>";
		$out .= "<td>".$h->{samples_he}."</td>";
		$out .= "<td>".$h->{samples_ho}."</td>";
		$out .= "<td>".$h->{ratio}."</td>";
		$out .= "<td>".$h->{consequence}."</td>";
		$out .= "<td>".$h->{model}."</td>";
		$out .= "</tr>";
	}
	
	$out .= "</tbody>";
	$out .= qq{</table>};
	return $out;
}

sub get_random_project {
	my ($buffer, $genome) = @_;
	my $use_genome;
	$use_genome = 'HG19_MT' if lc($genome) eq 'hg19';
	$use_genome = 'HG38_DRAGEN' if lc($genome) eq 'hg38';
	my $project = $buffer->newProject( -name => $buffer->getRandomProjectName($use_genome) );
	return $project;
}

sub get_patients_infos {
	my ($project_name) = @_;
	my $buffer = new GBuffer;
	my $project_id = get_project_id($buffer, $project_name);
	my $list_patients = $buffer->getQuery->getPatients($project_id);
	foreach my $h_pat (@$list_patients) {
		$dejavu_variants->{hash_users_projects}->{$project_name}->{patients}->{$h_pat->{name}}->{family} = $h_pat->{family};
		$dejavu_variants->{hash_users_projects}->{$project_name}->{patients}->{$h_pat->{name}}->{name} = $h_pat->{name};
		$dejavu_variants->{hash_users_projects}->{$project_name}->{patients}->{$h_pat->{name}}->{status} = $h_pat->{status};
		$dejavu_variants->{hash_users_projects}->{$project_name}->{patients}->{$h_pat->{name}}->{sex} = $h_pat->{sex};
		$dejavu_variants->{hash_users_projects}->{$project_name}->{patients}->{$h_pat->{name}}->{father} = $h_pat->{father};
		$dejavu_variants->{hash_users_projects}->{$project_name}->{patients}->{$h_pat->{name}}->{mother} = $h_pat->{mother};
		$dejavu_variants->{hash_users_projects}->{$project_name}->{patients}->{$h_pat->{patient_id}} = $dejavu_variants->{hash_users_projects}->{$project_name}->{patients}->{$h_pat->{name}};
	}
	$dejavu_variants->{hash_users_projects}->{$project_name}->{id} = $project_id;
	$dejavu_variants->{hash_users_projects}->{$project_id} = $project_name;
	die ("\n\nERROR: no patient found for NGS2024_7361. Die\n") if not exists $dejavu_variants->{hash_users_projects}->{$project_name}->{patients};
	$buffer = undef;
}

sub get_parquet_project_file {
	my ($project_name) = @_;
	my $buffer = new GBuffer;
	my $project_id = get_project_id($buffer, $project_name);
	my $parquets_dir = $buffer->dejavu_parquet_dir();
	my $parquet_file;
	$parquet_file = $parquets_dir.'/'.$project_name.'.'.$project_id.'.parquet' if -e $parquets_dir.'/'.$project_name.'.'.$project_id.'.parquet';
	$parquet_file = $parquets_dir.'/'.$project_name.'.'.$project_id.'.parquet.no_dejavu' if -e $parquets_dir.'/'.$project_name.'.'.$project_id.'.parquet.no_dejavu';
	$buffer = undef;
	return ($parquet_file, $project_id);
}

sub get_project_id {
	my ($buffer, $project_name) = @_;
	my $project = $buffer->newProject( -name => $project_name );
	my $project_id = $project->id();
	$project = undef;
	return $project_id;
}

sub get_genes_positions {
	my ($project_name, $gene_name) = @_;
	my $buffer = new GBuffer;
	my $project = $buffer->newProject( -name => $project_name );
	my $gene = $project->newGene($gene_name);
	my $chr_id = $gene->getChromosome->id();
	my $start = $gene->start() - 5000;
	my $end = $gene->end() + 5000;
	my $genome = $project->current_genome_version();
	$project = undef;
	$buffer = undef;
	return ($genome, $chr_id, $start, $end);
}

sub get_sql_positions {
	my ($project_name, $gene_name) = @_;
	my ($genome, $chr_id, $start, $end) = get_genes_positions($project_name, $gene_name);
	my $sql;
	if (lc($genome) eq 'hg38') {
		$sql = "pos38 BETWEEN $start AND $end AND concat(chr38)='$chr_id'";
	}
	elsif (lc($genome) eq 'hg19') {
		$sql = "pos19 BETWEEN $start AND $end AND concat(chr19)='$chr_id'";
	}
	$use_genome = lc($genome) if not $use_genome;
	return $sql;
}

sub get_sql_search {
	
}
