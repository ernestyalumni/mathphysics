"""Run the registered secondary grid with rational comparisons of both cost thresholds."""
from check_su2_cube import Q, cube_histogram, decimal_string, enclosure, rounded, trace_bounds
from character_control import electric


if __name__ == "__main__":
    hist = cube_histogram()
    print("beta\texcited_upper\tsufficient_for_1/80\tsufficient_for_1/45")
    for j in range(51,60):
        beta = Q(j,1000)
        lo, hi = trace_bounds(beta,hist)
        other_lo, other_hi = electric(beta)
        assert max(lo,other_lo) <= min(hi,other_hi)
        upper = rounded(enclosure("exp",24*beta)[1]*(hi-1),True)
        tests = []
        for denominator in (80,45):
            a,b = enclosure("exp",Q(1,denominator))
            square = (1+upper)**2
            assert square <= a or square > b
            tests.append(square <= a)
        print(beta, decimal_string(upper), *tests,sep="\t")
