"""Directed enclosures for the fourth-order homogeneous transverse coefficient."""
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, localcontext
import importlib.util
from pathlib import Path

src=Path(__file__).resolve().parents[1]/'YM-R16/check_sheet.py'
spec=importlib.util.spec_from_file_location('sheet',src)
sheet=importlib.util.module_from_spec(spec)
spec.loader.exec_module(sheet)


def plaquette(values, n, period):
    area=2*n*n*period
    q=(D(1)/256)**period
    levels=len(values)-1
    z=sheet.partition_bounds(values[:levels],area,q)
    result=[]
    for high,rounding in enumerate((ROUND_FLOOR,ROUND_CEILING)):
        with localcontext() as c:
            c.prec=55
            c.rounding=rounding
            total=D(0)
            for j in range(levels):
                amp=values[j][high]/values[0][1-high] if j else D(1)
                log_derivative=values[j+1][high]/values[j][1-high]+D(3*j)/(n*n)
                total+=amp**area*log_derivative
            if high:
                # For j=d-1, the log derivative is r_d+j/beta < 1+j/beta.
                total+=q**levels*((1+D(3*levels)/(n*n))/(1-q)+3*q/(n*n*(1-q)**2))
            result.append(total/z[1-high])
    return result


if __name__=='__main__':
    print('n\tbeta\tw_short low\tw_short high\tw_double low\tw_double high\tcoefficient low\tcoefficient high')
    for n in (18,24,32,64):
        values=[sheet.bessel_bounds(k,n*n,3) for k in range(1,18)]
        a=plaquette(values,n,1)
        b=plaquette(values,n,2)
        assert 0<b[0]<b[1]<a[0]<a[1]<1
        out=[]
        for high,rounding in enumerate((ROUND_FLOOR,ROUND_CEILING)):
            with localcontext() as c:
                c.prec=50
                c.rounding=rounding
                # Use difference-of-squares factorization, all factors positive.
                out.append(D(n**4)/2*(a[high]-b[1-high])*(a[high]+b[high]))
        assert 0<out[0]<out[1]
        print(n,f'{n*n}/3',*a,*b,*out,sep='\t')
