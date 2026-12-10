"""Enumerate connected subsets and visible boundaries of two small open grids."""


def neighborhood_tables(side):
    size = side**2
    tables = []
    for diagonal in (False, True):
        near = [0]*(1 << size)
        for i in range(size):
            x, y = i % side, i // side
            for j in range(size):
                dx, dy = abs(j % side-x), abs(j // side-y)
                if (max(dx, dy) if diagonal else dx+dy) == 1:
                    near[1 << i] |= 1 << j
        for mask in range(1, len(near)):
            bit = mask & -mask
            near[mask] = near[mask ^ bit] | near[bit]
        tables.append(near)
    return tables


def component(bit, mask, near):
    found = bit
    while True:
        grow = found | (near[found] & mask)
        if grow == found:
            return found
        found = grow


def check(side):
    grid, star = neighborhood_tables(side)
    all_sites = len(grid)-1
    components = 0
    boundaries = 0
    spanning_size = 0
    for c in range(1, all_sites):
        if component(c & -c, c, grid) != c:
            continue
        components += 1
        remaining = all_sites ^ c
        while remaining:
            d = component(remaining & -remaining, remaining, grid)
            remaining ^= d
            gamma = grid[c] & d
            n = gamma.bit_count()
            assert n and component(gamma & -gamma, gamma, star) == gamma
            outside = all_sites ^ gamma
            reach = component(c & -c, outside, grid)
            assert reach & (d & outside) == 0
            # Every candidate u in C and v in D\gamma satisfies the anchor bound.
            window = gamma
            for _ in range(n):
                window |= star[window]
            assert not ((c & ~window) and ((d & ~gamma) & ~window))
            boundaries += 1
            spanning_size += n >= side
    print(f'Q={side}x{side} connected_proper_nonempty={components} visible_boundaries={boundaries} size_at_least_side={spanning_size}')


if __name__ == '__main__':
    for side in (2, 4):
        check(side)
