# Convert a HOMER peak/TSS table to BED, reproducing HOMER's pos2bed.pl line for line.
#
#   awk -f pos2bed.awk <tss.txt> > <tss.bed>
#
# Header lines ("#...") pass through unchanged. For every other row: start becomes
# 0-based, the score (column 6) is rounded half up to an integer, and the strand is "-"
# for "-" or "1" and "+" otherwise. Rows with fewer than five fields, or whose start does
# not look like a number, are skipped, as pos2bed.pl skips them.
BEGIN { FS = "\t"; OFS = "\t" }
{ sub(/\r+$/, ""); gsub(/\r/, "") }
/^#/ { print; next }
{
    # Perl's split drops trailing empty fields, so count only up to the last non-empty one.
    n = NF
    while (n > 0 && $n == "") n--
    if (n < 5) next
    if ($3 ~ /^[^0-9.\-]/) next
    start = $3 - 1
    end = $4
    v = (n > 5) ? $6 : 0
    if (v ~ /^[0-9e+.\-]+$/) {
        x = v + 0.5
        v = int(x)
        if (v > x) v--
    } else {
        v = 1
    }
    if (start < 0) start = 0
    if (end + 0 < 0) end = 0
    print $2, start, end, $1, v, ($5 == "1" || $5 == "-") ? "-" : "+"
}
