#####################################################
# VMD Script: Sliding Box Density Along X-axis     #
# Usage: vmd -dispdev text -e box_going_up_up_up.tcl -args <box_A> [outdir]
#####################################################

# 1) Load trajectory
mol new "lamina.psf" type psf
mol addfile "MD-Cycle-01.dcd" type dcd waitfor all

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
file mkdir $outdir

set half_side [expr {$box_side / 2.0}]
set nframes [molinfo top get numframes]

set outname [file join $outdir [format "box_%.0fA.dat" $box_side]]
set outfile [open $outname "w"]
puts $outfile "# x_center  avg_water_oxygens  density(molec/A^3)"

set volume [expr {$box_side * $box_side * $box_side}]

# Box is 100 A centered at 0; last valid start: +50 - box_side
set x_min -50.0
set x_max_start [expr {50.0 - $box_side}]
# Bins: x_min = -50, -49.5, ... step 0.5 A
set n_bins [expr {int(floor(($x_max_start + 50.0) / 0.5 + 1.0e-9)) + 1}]
puts stderr [format {--- box_side=%.1f A  frames=%d  x-bins=%d (step 0.5 A; inner loop = all frames per bin) ---} $box_side $nframes $n_bins]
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
