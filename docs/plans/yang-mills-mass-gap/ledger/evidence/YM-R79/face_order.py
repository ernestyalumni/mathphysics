"""Verify the triangular face integrations on a periodic cubic spatial graph."""
from itertools import product


def check(side):
    face_ids = set()
    all_edges = {(x, y, z, a) for x, y, z in product(range(side), repeat=3) for a in range(3)}
    known = set()
    coords = [(x, y) for x, y in product(range(side), repeat=2) if x or y]

    def face(x, y, z, a, b):
        key = (x, y, z, min(a,b), max(a,b))
        assert key not in face_ids
        face_ids.add(key)
        v = (x, y, z)
        va, vb = list(v), list(v)
        va[a] = (va[a]+1)%side
        vb[b] = (vb[b]+1)%side
        return {(*v,a), (*va,b), (*vb,a), (*v,b)}

    def reveal_face(edges, expected):
        assert len(edges)==4 and edges-known=={expected}
        known.add(expected)

    # Base dual tree: parent is the face to the left if x>0, otherwise below.
    dual_parents = {(x,y,0,1 if x else 0) for x,y in coords}
    known.update(e for e in all_edges if e[2]==0 and e[3]!=2 and e not in dual_parents)
    for x,y in sorted(coords,key=sum,reverse=True):
        reveal_face(face(x,y,0,0,1),(x,y,0,1 if x else 0))

    known.update(e for e in all_edges if e[3]==2 and e[2]<side-1)
    for z in range(side-1):
        for x,y in product(range(side), repeat=2):
            for a in (0,1):
                reveal_face(face(x,y,z,a,2),(x,y,z+1,a))

    # A site tree for the final seam, traversed parent first.
    known.add((0,0,side-1,2))
    for x,y in sorted(coords,key=sum):
        px,py,a=(x-1,y,0) if x else (x,y-1,1)
        reveal_face(face(px,py,side-1,a,2),(x,y,side-1,2))
    assert known==all_edges and len(face_ids)==2*side**3-2
    print(f"L={side}: {len(face_ids)} distinct faces each contain one fresh Haar edge; M-k=3")


if __name__=="__main__":
    for side in (5,6,7):
        check(side)
