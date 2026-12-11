package cache_utility;
use strict;
use Term::ANSIColor;
use IO::Prompt;
use colored; 

sub clean {
		my ($project_name,$yes) = @_;
		my $buffer = GBuffer->new();
		my $project = $buffer->newProject( -name => $project_name );
			my $tr = $project->rocks_cache_2_root_dir()."/".$project->name;
		my $cache_directory_actual = $project->getCacheDir();
		 unless( $yes){
		my $choice = prompt(colored ['black ON_BRIGHT_YELLOW'],"delete  $cache_directory_actual and $tr (y/n) ? ") unless $yes;;
		die() if ($choice ne "y"); 
		$choice = prompt(colored ['black ON_BRIGHT_CYAN'],"no regret :  $cache_directory_actual  and $tr (y/n) ? ") unless $yes;
		die() if ($choice ne "y");
		}
		colored::stabilo("cyan","As you wish ....");
		system ("rm -rf $cache_directory_actual/*");
		system("rmdir $cache_directory_actual");
		my $tr2 = $project->tiny_rocks_cache_dir();
		system ("rm -rf $tr/*") if -e $tr2;
		system("rmdir $cache_directory_actual");
		system("rmdir $tr");
}


sub check_version {
	my ($project_name,$yes,$nobackup) = @_;
	my $tb = Text::Table->new( (" ", colored::stabilo("magenta","Actual", 1), colored::stabilo("magenta","Latest", 1),, colored::stabilo("magenta","Status", 1) ) );
	
	my $hchange ={};
	my $buffer = GBuffer->new();
	my $project = $buffer->newProject( -name => $project_name );
	my $query =  $buffer->getQuery();
	my $gencode_actual = $project->gencode_version();
	my $change;
	my $gencode_available = $query->getMaxGencodeVersion($project->id);;
	my $cache_directory_actual = $project->getCacheDir();
	my $genome_version = $project->annotation_genome_version();
		print "\033[H\033[J";
	colored::stabilo("magenta","\n\n======================= Check Version =========================");
	colored::stabilo("green","\nGenome Version: $genome_version\n");
	
	#colored::stabilo("red","Too bad you are not eligible to a genCode update.") unless $project->is_gencode_upgradable();
	my @lines;
	push(@{$lines[0]},"GENCODE");
	push(@{$lines[0]},colored::stabilo("cyan","$gencode_actual", 1));
	push(@{$lines[0]},colored::stabilo("white","N/A", 1)) unless $project->is_gencode_upgradable();
	if ($project->is_gencode_upgradable()){
	if ($gencode_actual < $gencode_available) {
		push(@{$lines[0]},colored::stabilo("yellow","$gencode_available", 1)); 
		push(@{$lines[0]},colored::stabilo("red","Update", 1)); 
	#	colored::stabilo("yellow","You are Lucky a new GENCODE version is avaliable ");
	#	colored::stabilo("yellow","Project $project_name GENCODE actual version:  * $gencode_actual *   vs latest version : * $gencode_available *");
		$hchange->{gencode} ++;
	
	}
	else {
		
		push(@{$lines[0]},colored::stabilo("green","$gencode_available", 1)); 
		push(@{$lines[0]},colored::stabilo("green","OK", 1)); 
	#	colored::stabilo("green","Project $project_name GENCODE actual version: $gencode_actual  vs latest version : $gencode_available");
		print  "\n ";
	}
	}
	
#	colored::stabilo("magenta","======================= Public Database  =========================");
	
	my $version_actual = $project->public_database_version();
	my $version_available = $query->getMaxPublicDatabaseVersion($project->id);
	push(@{$lines[1]},"Public Database");
	push(@{$lines[1]},colored::stabilo("cyan","$version_actual", 1));
	
	if ( $version_actual < $version_available) {
		push(@{$lines[1]},colored::stabilo("yellow","$version_available", 1));
		push(@{$lines[1]},colored::stabilo("red","Update", 1)); 
		$hchange->{public_database} ++;
	}
	else {
		push(@{$lines[1]},colored::stabilo("green","$version_available", 1)); 
		push(@{$lines[1]},colored::stabilo("green","OK", 1)); 
	}
		$tb->load(@lines);
		print $tb;
	
	if (exists $hchange->{gencode}){
          my $choice = "y";
			 $choice = prompt("\nDo you want to upgrade your GENCODE Version   (y/n) ? ") unless $yes;
			if ($choice eq "y"){
				$change =1;
			} 
			else {
				delete $hchange->{gencode};
			}
	}

	if (exists $hchange->{public_database}){
			print "\n-------------------************----------------\n";
          	my $choice = "y";
			 $choice = prompt("\nDo you want to upgrade your PUBLIC  RELEASE   (y/n) ? ") unless $yes;
			if ($choice eq "y"){
				$change = 1;
			} 
			else {
				delete $hchange->{public_database};
			}
	}
	
	
	
	if (keys %$hchange){
		if ($project->isGenome or $project->isExome){
			my $choice = "y";
			  $choice = prompt("\nDo you want to backup  your cache  (y/n) ? ") unless $yes;
			if ($choice ne "y"){
				$nobackup = 1;
			} 
		}
		colored::stabilo("cyan","please wait , archiving old cache  : $nobackup");
		my $archives_dir = $buffer->getDataDirectory("archives");
		my $archives_name = $archives_dir."/".$project->name.".".$project->genome_version.".$gencode_actual.$version_actual".".tar";
		unless ($nobackup){
		system("tar -cvf $archives_name $cache_directory_actual >/dev/null && pigz -p 10 $archives_name");
		unless (-e $archives_name.".gz"){
			colored::stabilo("red","Opps I'm not able to backup your files "."$archives_name");
			#die();
			#return;
		}
		}
		print colored ['green'],"\n backup ok ... "."\n";
		my $choice = "y";
		 #$choice = prompt(colored ['black ON_BRIGHT_YELLOW'],"delete  $cache_directory_actual (y/n) ? ") unless $yes;;
		die() if ($choice ne "y"); 
		#$choice = prompt(colored ['black ON_BRIGHT_CYAN'],"no regret :  $cache_directory_actual (y/n) ? ") unless $yes;
		die() if ($choice ne "y");
		colored::stabilo("cyan","As you wish ....");
		#system ("rm -r $cache_directory_actual/*");
		#system("rmdir $cache_directory_actual");
		colored::stabilo("yellow"," proceed to database "."\n");
		if (exists $hchange->{gencode}){
			$project->update_gencode_version();
			delete $project->{gencode_version};
			print colored ['red'],"\nHmmm .... it's look like your upgrade is OK ...\n".$project->gencode_version();
		}
		if (exists $hchange->{public_database}){
			
			$project->update_public_database_version();
			delete $project->{public_database_version};
			colored::stabilo("green","\nAnd now the current Public Release is  :".$project->public_database_version()."\n");
		}
	}
	print "\n";
	colored::stabilo("green"," LET'S GO   !!!! " );
	print "Press <Enter> or <Return> to continue: ";
	my $resp = <STDIN> unless $yes;
	$buffer = undef;
	$project = undef;
}
#  

sub control_patients {
	my ($project_name,$yes) = @_;
	#return if $giab;
	my $buffer = GBuffer->new();
	my $project = $buffer->newProject( -name => $project_name );
	print "\033[H\033[J";
	colored::stabilo("yellow","\n\n======================= Check Sex =========================\n\n");
	my $tb = Text::Table->new(colored::stabilo("magenta","Patient", 1), colored::stabilo("magenta","BD", 1),colored::stabilo("magenta","Estimated",1), colored::stabilo("magenta","SRY", 1)  );
	my $lines;
	my $error;
	foreach my $patient (@{$project->getPatients}){
		my $s1 = $patient->sex;
		my $s2 = $patient->compute_sex;
		my $cov_sry  = $patient->coverage_SRY();
		my $color= "green";
		if ($s1 ne $s2 && $s2 ne "-1") {
			push(@$error,$patient);
			$color = "red";
		}
		if ($s2 eq "-1") {
			#push(@$error,$patient);
			$color = "grey";
		}
			push(@$lines,[colored::stabilo("$color",$patient->name,1),colored::stabilo("$color",$s1,1),colored::stabilo("$color",$s2,1),colored::stabilo("$color",$cov_sry,1)] ); 
		
	}
	$tb->load(@$lines);
	print $tb;
	if ($error){
	 my $choice = prompt("\nDo you want to update  the sex  (y/n) ? ") unless $yes;
			if ($choice eq "y"){
				change_sex($buffer,$error,$yes);
			} 
			else {
				my $second_choice = prompt("\nDo you want to continue anyway  (y/n) ? ", -yes) unless $yes;
				exit unless ($second_choice);
			}
	}
	else {
		colored::stabilo("green"," PERFECT   !!!! " );
		sleep(1);
		unless ($yes){
			print "Press <Enter> or <Return> to continue: ";
			my $resp = <STDIN>;
			print "\033[H\033[J";
		}
	}
	$project = undef;
	$buffer = undef;
}

sub change_sex {
	my ($buffer,$patients,$yes) = @_;
	my $dbh = $buffer->dbh;
print "\033[H\033[J";
$dbh->{AutoCommit} = 0;

my ($user, $current_user, $host) = $dbh->selectrow_array(

    q{SELECT USER(), CURRENT_USER(), @@hostname}

);

warn "USER()=$user\n";

warn "CURRENT_USER()=$current_user\n";

warn "SERVER=$host\n";

	foreach my $patient (@$patients){
		warn $patient->name;
		print colored::stabilo("bold cyan"," - ".$patient->name." ".$patient->sex." ==> ".$patient->compute_sex,1)."\n";
		my $s = $patient->compute_sex;
		my $id = $patient->id;
		 my $sql = qq{    
               UPDATE PolyprojectNGS.patient SET sex = $s WHERE patient_id = $id;
        };
        $dbh->do($sql) or die($sql);
	} 
	 my $choice = prompt("\nConfirm  (y/n) ? ") unless $yes;
			if ($choice eq "y"){
				$dbh->commit;
			} 
			else {
				$dbh->rollback;
				exit;
			}
	#print "restart dude ?";
	#warn qq{run_cluster.pl -cmd=\"$Bin/scripts/scripts_pipeline/dude/dude.pl -project=}.$project->name.qq{ -fork=24\"};
	#system(qq{run_cluster.pl -cmd=\"$Bin/scripts/scripts_pipeline/dude/dude.pl -project=}.$project->name.qq{ -fork=24\" -cpu=24});	
}


1;