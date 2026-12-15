#!/usr/bin/env perl
use FindBin qw($Bin);
use lib "$Bin/../GenBo";
use lib "$Bin/../GenBo/lib/GenBoDB";
use lib "$Bin/../GenBo/lib/obj-nodb";
use  File::Temp;
use Data::Dumper;
use Getopt::Long;
use Carp;
use GBuffer;
use CGI qw/:standard :html3/;
use Storable qw(store retrieve freeze);
use List::MoreUtils qw(natatime);
use JSON::XS;
use GBuffer;  
use MCE::Loop;

 my $project_name;
my $final_vcf;
my $log_file;
my $patient_name;
my $fork;
my $cgi = new CGI();

my $project_name = $cgi->param("project");
my $force = $cgi->param("force");

my $buffer = GBuffer->new();
my $project = $buffer->newProject( -name => $project_name );
my $dir = $project->getVariationsDir("amplicon");
	my $json_file = "$dir/pileup2.json";
	unlink $json_file if $force;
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

my $file =  $project->project_path."/hotspot.bed";
my $positions = read_bed($file);
$project->preload();
$project->disconnect();
my $pileup = {};

MCE::Loop::init {

    chunk_size => 1,

    max_workers => 10,

    gather => sub {

        my ($result) = @_;

        my $patient = $result->{patient};
		
        foreach my $region (keys %{$result->{data}}) {

            $pileup->{$region}{$patient} = $result->{data}{$region};

        }

    }

};
mce_loop {

    my ($mce,$patients) = @_;
	my $patient = $patients->[0];
    my $patient_name = $patient->name;
    my $bam = $patient->getAlignmentFile();
    warn "START $patient_name : $bam\n";

    my $hts = Bio::DB::HTS->new(
		-fasta=> $project->getGenomeFasta(),
        -bam => $bam,

    );
	$hts->max_pileup_cnt(3200000);
    my %patient_pileup;

    foreach my $p (@$positions) {

        my $region =  $p->{chr} . ":" . $p->{start} . "-" . $p->{end}.":".$p->{ref}."/".$p->{alt}.":".$p->{name};
		
        my $r = _pileup2(

            $p->{chr},

            $p->{start},

            $p->{end},

            $hts,
            $p->{ref},
            $p->{alt}

        );
        $patient_pileup{$region} = {

            pileup => $r

        };

    }
    

    MCE->gather({

        patient => $patient_name,

        data    => \%patient_pileup

    });
} @{$project->getPatients};

MCE::Loop::finish;

#
#my $pileup;
#
#foreach my $patient (@{$project->getPatients()}){
#	my $bam = $patient->getAlignmentFile();
#	    my $hts = Bio::DB::HTS->new(
#
#        -bam => $bam,
#
#    );
#    
#	foreach my $p (@$positions) {
#	 my $r = _pileup ($p->{chr},$p->{start},$p->{end},$hts); 
#	 $pileup->{$p->{chr}.":".$p->{start}."-".$p->{end}}->{$patient->name}->{pileup} = $r;
#	 
#		
#	}
#}

warn Dumper $pileup;

print $cgi->header(

    -type => 'application/json',

    -charset => 'utf-8'

);

open(my $fh, ">", $json_file)

    or die "Impossible d'ouvrir $json_file : $!";

print $fh encode_json($pileup);

close($fh) or die "Erreur fermeture $json_file : $!";
print encode_json($pileup);

exit(0);


sub _pileup {

    my ($chr, $start, $end, $hts) = @_;

    my %res;

    # BED = 0-based / end exclusive

    #

    # pileup() utilise une région 1-based.

    #

    # BED chr 100 101

    # correspond à la position 101 en coordonnées 1-based.

    my $region = $chr . ":" . ($start ) . "-" . ($end);
#    $res{$start} = {
#
#            A     => 0,
#
#            T     => 0,
#
#            C     => 0,
#
#            G     => 0,
#
#            N     => 0,
#
#            INS   => 0,
#
#            DEL   => 0,
#
#            depth => 0,
#
#        };
#	warn $region;
    # --------------------------------------------------------

    # Callback appelé pour chaque position

    # --------------------------------------------------------
sub deletions_at_position {

    my ($alignment, $target_pos) = @_;

    my $ref_pos = $alignment->start;
    my (@ta) = $alignment->padded_alignment;
    foreach my $op (@{$alignment->cigar_array}) {
        my ($type, $len) = @$op;
        if ($type eq 'D') {
            # On compte uniquement les délétions d'UNE base
			if (
            #if ($len == 1 &&

                $target_pos >= $ref_pos &&

                $target_pos < $ref_pos + $len) {

                return 1;

            }

            $ref_pos += $len;

        }

        elsif ($type eq 'M' || $type eq '=' || $type eq 'X' || $type eq 'N') {

            $ref_pos += $len;

        }

    }

    return 0;

}


    my $callback = sub {

        my ($seqid, $pos, $pileups) = @_;

        # Sécurité : pileup peut légèrement déborder

        # de la région demandée.
	
        return if $pos < $start;

        return if $pos > $end;
        	warn $pos;
        my $r = {

            A     => 0,

            T     => 0,

            C     => 0,

            G     => 0,

            N     => 0,

            INS => 0,

            DEL   => 0,

            depth => 0,

        };
		warn "end";
        foreach my $p (@$pileups) {
        	
			# next if rand() >= 0.10;
            $r->{depth}++;
            # ------------------------------------------------

            # Délétion

            # ------------------------------------------------

            if ($p->is_del) {
			#	my $indel = $p->indel;
			#	warn $p->indel;
			#warn deletions_at_position($p->alignment,$pos);
			 $r->{DEL}++  if (deletions_at_position($p->alignment,$pos));
               #if $indel == 1;
                next;

            }
            
            # ------------------------------------------------

            # Insertion

            # ------------------------------------------------

            if ($p->indel > 0) {
            	$r->{INS}++;
            	next;
            }

            # ------------------------------------------------

            # Base du read

            # ------------------------------------------------

            my $alignment = $p->alignment;
            my $qpos = $p->qpos;

            my $seq = $alignment->qseq;

            my $base = substr($seq, $qpos, 1);
            $base = uc($base);

            if ($base eq 'A') {

                $r->{A}++;

            }

            elsif ($base eq 'T') {

                $r->{T}++;

            }

            elsif ($base eq 'C') {

                $r->{C}++;

            }

            elsif ($base eq 'G') {

                $r->{G}++;

            }

            else {

                $r->{N}++;

            }

            # ------------------------------------------------

            # Insertion

            #

            # indel > 0 = insertion après cette position

            # ------------------------------------------------

            my $indel = $p->indel;

            if ($indel > 0) {

                $r->{INS}++;

            }

        }

        # On ne stocke que les positions réellement couvertes.

        #

        # Si tu veux aussi les positions avec profondeur 0,

        # il faudra les initialiser avant le pileup.
		if ($r->{depth}> 5 ){
        	$res{$pos} = $r;
       }

    };

    # --------------------------------------------------------

    # Exécution du pileup

    # --------------------------------------------------------

    $hts->pileup(

        $region,

        $callback

    );
	
    return \%res;

}


sub _pileup2 {

    my ($chr, $start, $end, $hts,$vref,$valt) = @_;

    my %res;

    my $region = $chr . ":" . ($start ) . "-" . ($end);

	my %counts;
	my $cp;
	$hts->pileup($region, sub {
    my ($seqid, $pos, $pileups) = @_;
	 return if $pos < $start;
    foreach my $p (@$pileups) {

        my $alignment = $p->alignment;
  		my $read_id = $alignment->qname;

        next if $seen{$read_id}++;
        my $motif = get_padded_motif(
            $alignment,
            $pos,
            length($vref)
        );

        next unless defined $motif;
        $counts{$motif}++;
        $cp ++;
        warn $cp if $cp % 10000 == 0;
    }
    
});
 
 
if  (length($vref) == 1){
	  my $r = {

            A     => 0,

            T     => 0,

            C     => 0,

            G     => 0,

            N     => 0,

            INS => 0,

            DEL   => 0,

            depth => 0,

        };
        foreach my $motif (sort { $counts{$b} <=> $counts{$a} } keys %counts) {
        	
        	 $r->{$motif} =  $counts{$motif};
        	 $r->{DEL} = delete  $r->{$motif} if $motif eq "-";
        	  
        }
        $r->{depth} = $cp;
        return $r;
      
}

else {
		  my $r;
        
        $r->{$vref} =  delete $counts{$vref};
        $r->{$valt} =  delete $counts{$valt};
        $r->{depth} =  $cp;
        my $max;
        my $other;
         
        foreach my $motif (sort { $counts{$b} <=> $counts{$a} } keys %counts) {
        	$other +=  $counts{$motif};
        	unless ($max) {
        		$max = $motif.":".$counts{$motif};
        	}
        	  
        }
        $r->{depth} = $cp;
        $r->{other} = $other;
        $r->{max} = $max;
        return $r;
}

foreach my $motif (sort { $counts{$b} <=> $counts{$a} } keys %counts) {
    print "$motif\t$counts{$motif}\n";
}
die();

}


sub get_padded_motif {
    my ($alignment, $pos, $length) = @_;

    my ($ref, $matches, $query) = $alignment->padded_alignment;

    my $first_base = index($ref, substr($ref, $ref =~ /[^-]/ ? $-[0] : 0, 1));
    return undef if $first_base < 0;

    my $start = $first_base + ($pos - $alignment->start);

    return undef if $start < 0;

    my $motif = '';
    my $nb_ref = 0;
    my $end = $pos + $length - 1;

    for (my $i = $start; $i < length($ref); $i++) {

        my $r = substr($ref, $i, 1);
        my $q = substr($query, $i, 1);

        if ($r eq '-') {
            $motif .= $q if $nb_ref > 0 && $nb_ref < $length;
            next;
        }

        $motif .= $q;
        $nb_ref++;

        last if $nb_ref == $length;
    }

    return undef if $nb_ref != $length;

    return $motif;
}


sub read_bed {
	my ($bed_file) = @_;
	my @positions;

open(my $BED, '<', $bed_file)

    or die "Cannot open $bed_file: $!\n";

while (<$BED>) {

    chomp;

    next if /^\s*$/;

    next if /^\s*#/;

    my @line = split(" ");

    die "BED invalide : $_ \n".scalar(@line) if @line < 3;

    my ($chr, $start, $end,$all,$name) = @line[0,1,2,3,4];
	my ($ref,$alt) = split("/",$all);
	warn "-".$alt."-";
    push @positions, {
        chr   => $chr,
        start => $start,
        end   => $end,
        ref=> $ref,
        alt=> $alt,
        name=>$name,
    };
}

close($BED);
return \@positions;
	
}