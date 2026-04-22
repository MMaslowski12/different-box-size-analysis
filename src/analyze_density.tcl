#####################################################
# VMD: sliding / center-only cubic water density.   #
# vmd -e ... -args <box_A> <outdir> [center]        #
#   center: one bin with x centered at 0 (fast).  #
# Optional env: SIM_PSF, SIM_DCD (default lamina, MD-Cycle-01)
#####################################################

if {[info exists env(SIM_PSF)]} {
    set psf_name $env(SIM_PSF)
} else {
    set psf_name "lamina.psf"
}
if {[info exists env(SIM_DCD)]} {
    set dcd_name $env(SIM_DCD)
} else {
    set dcd_name "MD-Cycle-01.dcd"
}
mol new $psf_name type psf
mol addfile $dcd_name type dcd waitfor all

# 2) Box side (Å) and output directory from argv
if {[llength $argv] >= 1} {
    set box_side [expr double([lindex $argv 0])]
} else {
    set box_side 15.0
}
if {[llength $argv] >= 2} {
    set outdir [lindex $argv 1]
} else {
    set outdir "."
}
if {[llength $argv] >= 3 && [lindex $argv 2] eq "center"} {
    set center_only 1
} else {
    set center_only 0
}
file mkdir $outdir

set half_side [expr {$box_side / 2.0}]
set nframes [molinfo top get numframes]

set outname [file join $outdir [format "box_%.0fA.dat" $box_side]]
set outfile [open $outname "w"]
puts $outfile "# x_center  avg_water_oxygens  density(molec/A^3)"

set volume [expr {$box_side * $box_side * $box_side}]

if {$center_only} {
    set x_min [expr {-$half_side}]
    set x_max_start [expr {-$half_side}]
    set n_bins 1
    puts stderr [format {--- CENTER-ONLY: box=%.1f A  frames=%d  (x=0) ---} $box_side $nframes]
} else {
    set x_min -50.0
    set x_max_start [expr {50.0 - $box_side}]
    set n_bins [expr {int(floor(($x_max_start + 50.0) / 0.5 + 1.0e-9)) + 1}]
    puts stderr [format {--- box_side=%.1f A  frames=%d  x-bins=%d (step 0.5 A) ---} $box_side $nframes $n_bins]
}
flush stderr

set ibin 0
while {$x_min <= $x_max_start} {
    incr ibin
    set x_hi [expr {$x_min + $box_side}]
    set y_lo [expr {-$half_side}]
    set y_hi [expr {$half_side}]
    set z_lo [expr {-$half_side}]
    set z_hi [expr {$half_side}]
    set x_center [expr {$x_min + $half_side}]

    set atoms_in_box {}

    for {set frame 0} {$frame < $nframes} {incr frame} {
        set sel [atomselect top \
            "name OH2 and \
             x >= $x_min and x <= $x_hi and \
             y >= $y_lo and y <= $y_hi and \
             z >= $z_lo and z <= $z_hi" \
            frame $frame]
        lappend atoms_in_box [$sel num]
        $sel delete
    }

    set sum 0.0
    foreach count $atoms_in_box {
        set sum [expr {$sum + $count}]
    }
    set avg_atoms [expr {$sum / double($nframes)}]

    set density [expr {$avg_atoms / $volume}]

    puts $outfile [format "%.2f  %.4f  %.6f" $x_center $avg_atoms $density]

    if {$center_only} {
        set frame_outname [file join $outdir [format "box_%.0fA_frames.dat" $box_side]]
        set frame_out [open $frame_outname "w"]
        puts $frame_out "# frame_index  density(molec/A^3)"
        for {set f 0} {$f < $nframes} {incr f} {
            set fd [expr {double([lindex $atoms_in_box $f]) / $volume}]
            puts $frame_out [format "%d %.8f" $f $fd]
        }
        close $frame_out
        set nblk 10
        set base [expr {$nframes / $nblk}]
        set rem [expr {$nframes % $nblk}]
        set f0 0
        set parts {}
        for {set b 0} {$b < $nblk} {incr b} {
            if {$b < $rem} {
                set sz [expr {$base + 1}]
            } else {
                set sz $base
            }
            if {$sz < 1} {
                lappend parts [format "%.6f" 0.0]
                continue
            }
            set ssum 0.0
            set f1 [expr {$f0 + $sz - 1}]
            for {set f $f0} {$f <= $f1} {incr f} {
                set ssum [expr {$ssum + double([lindex $atoms_in_box $f])}]
            }
            set blkd [expr {($ssum / double($sz)) / $volume}]
            lappend parts [format "%.6f" $blkd]
            set f0 [expr {$f0 + $sz}]
        }
        puts $outfile [format "# n_frames %d" $nframes]
        puts $outfile [format "# block_densities_10 %s" [join $parts " "]]
    }

    # Text progress on stderr every ~5% or every 5 bins (whichever is coarser)
    set pct [expr {100.0 * $ibin / double($n_bins)}]
    set step5 [expr {max(1, int(ceil($n_bins / 20.0)))}]
    if {$ibin == 1 || $ibin == $n_bins || ($ibin % $step5) == 0} {
        set w 30
        set filled [expr {int(round($w * $ibin / double($n_bins)))}]
        if {$filled > $w} { set filled $w }
        set bar [string repeat {#} $filled][string repeat {.} [expr {$w - $filled}]]
        puts stderr [format {[%s] %5.1f%%  bin %d/%d  x_center=%.2f} $bar $pct $ibin $n_bins $x_center]
        flush stderr
    }

    set x_min [expr {$x_min + 0.5}]
}

close $outfile
puts stderr ""
puts "Done! Output written to $outname"
quit
