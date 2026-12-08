# Join the two requested correlator blocks to the original report by beta, channel and lag.
BEGIN { print "beta channel lag author_meff replay_meff" }
/^corr / {
    active = index($0, "dims=[16, 4, 2, 2] ") && index($0, "ordered=true")
    split($0, fields, "beta=")
    split(fields[2], values, " ")
    beta = values[1]
    active = active && (beta == 8 || beta == 64)
    next
}
active && / meff=/ {
    split($2, lag, "=")
    split($NF, mass, "=")
    key = beta SUBSEP $1 SUBSEP lag[2]
    if (FILENAME == ARGV[1]) {
        original[key] = mass[2]
    } else {
        if (!(key in original) || key in seen) {
            invalid = 1
            exit
        }
        print beta, $1, lag[2], original[key], mass[2]
        seen[key] = 1
        rows++
    }
}
END { if (invalid || rows != 48) exit 1 }
