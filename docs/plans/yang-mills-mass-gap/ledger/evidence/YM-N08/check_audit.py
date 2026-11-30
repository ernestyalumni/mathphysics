"""Positive and negative structural controls for the campaign stream validator."""
from io import BytesIO
from stream_audit import audit


def run():
    settings = dict(length=2, period=2, coupling="1.25", seed=71, measurements=200)
    lines = [b"# dispersion_scan L=2 T=2 beta=1.25 therm=2000 meas=200 every=5 seed=71 bin=100 tmax=1 levels=0,4,8,16\n"]
    for kind, rank, counts in (("G",3,(1,3,3,1)),("P",2,(1,2,1))):
        for index, count in enumerate(counts):
            coords = (0,)*(rank-index)+(1,)*index
            lines.append(("# "+kind+" "+str(index)+" "+" ".join(map(str,coords))+" "+str(count)+"\n").encode())
    first_data = len(lines)
    for block in range(2):
        for kind, count, width in (("G",4,20),("P",3,20),("GB",1,4)):
            for index in range(count):
                row = [kind,str(block),str(index),"100"]+["0"]*width
                lines.append(("\t".join(row)+"\n").encode())
    def verify(data, **kwargs):
        return audit(BytesIO(b"".join(data)), **settings, **kwargs)
    result = verify(lines)
    assert result["complete_bins"] == 2 and result["torelon_classes"] == 3
    partial = verify(lines[:-2]+[lines[-2][:9]],partial=True)
    assert (partial["complete_bins"],partial["trailing_complete_rows"],partial["trailing_bytes"]) == (1,6,9)
    cases = {
        "wrong seed": [lines[0].replace(b"seed=71",b"seed=72")]+lines[1:],
        "wrong class multiplicity": lines[:2]+[lines[2][:-2]+b"1\n"]+lines[3:],
        "absent catalog entry": lines[:2]+lines[3:],
        "missing data row": lines[:first_data]+lines[first_data+1:],
        "duplicate data class": lines[:first_data+1]+[lines[first_data]]+lines[first_data+2:],
        "wrong bin id": lines[:-1]+[lines[-1].replace(b"GB\t1",b"GB\t0")],
        "wrong sample count": lines[:-1]+[lines[-1].replace(b"100",b"99")],
        "nonfinite": lines[:-1]+[lines[-1][:-2]+b"nan\n"],
        "truncated complete": lines[:-1]+[lines[-1][:-1]],
        "early end": lines[:-1],
    }
    for label, data in cases.items():
        try:
            verify(data)
        except ValueError:
            continue
        raise AssertionError(label+" was incorrectly accepted")
    print("complete and interrupted fixtures passed; all",len(cases),"structural corruptions rejected")


if __name__ == "__main__":
    run()
