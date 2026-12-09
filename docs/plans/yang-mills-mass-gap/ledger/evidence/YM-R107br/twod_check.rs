//! Independent exact check of the YM-R107b inequality on two-dimensional SU(2)
//! lattice gauge theory. Decimal interval arithmetic, 48 significant digits,
//! standard library only.
//!
//! Derived formulas (not taken from the note's script):
//!   exp(beta * a_0(U)) = sum_j alpha_j chi_j(U),
//!   alpha_j = 2 (2j+1) / beta * I_{2j+1}(beta),
//!   f_j = alpha_j / (2j+1) = 2 I_{2j+1}(beta) / beta,
//!   Z(L1,L2) = sum_j f_j^{L1 L2},
//!   A_0 = sum_{j integer} f_j^{area},   A_1 = sum_{j half-integer} f_j^{area}.
//! Ratios depend only on w_k = I_k(beta) / I_1(beta), k = 2j+1:
//!   odd k -> sector 0, even k -> sector 1.

use std::env;
use std::process::ExitCode;

const ND: usize = 48;

#[derive(Clone, Copy)]
struct Dec {
    /// Scientific form: (dig[0].dig[1]...) * 10^exp, dig[0] in 1..=9 if not zero.
    zero: bool,
    exp: i32,
    dig: [u8; ND],
}

#[derive(Clone, Copy)]
struct Iv {
    lo: Dec,
    hi: Dec,
}

fn zero() -> Dec {
    Dec { zero: true, exp: 0, dig: [0; ND] }
}

fn is_zero(d: &Dec) -> bool {
    d.zero
}

fn norm(mut d: Dec) -> Dec {
    if d.zero {
        return zero();
    }
    let mut i = 0;
    while i < ND && d.dig[i] == 0 {
        i += 1;
    }
    if i == ND {
        return zero();
    }
    if i > 0 {
        let mut ndig = [0u8; ND];
        ndig[..ND - i].copy_from_slice(&d.dig[i..]);
        d.dig = ndig;
        d.exp -= i as i32;
    }
    d.zero = false;
    d
}

fn from_u32(mut n: u32) -> Dec {
    if n == 0 {
        return zero();
    }
    let mut tmp = [0u8; 16];
    let mut k = 0;
    while n > 0 {
        tmp[k] = (n % 10) as u8;
        n /= 10;
        k += 1;
    }
    let mut d = zero();
    d.zero = false;
    d.exp = (k as i32) - 1;
    for i in 0..k {
        d.dig[i] = tmp[k - 1 - i];
    }
    d
}

fn from_digits_exp(digs: &[u8], exp: i32, round_up_if_rem: bool, rem: bool) -> Dec {
    // digs[0] is the leading digit of a number with value (0.digs shifted) * 10^{exp+1}
    // We interpret the input as an integer sequence whose first digit has place 10^exp.
    let mut d = zero();
    if digs.iter().all(|&x| x == 0) && !rem {
        return zero();
    }
    let mut i = 0;
    while i < digs.len() && digs[i] == 0 {
        i += 1;
    }
    if i == digs.len() {
        // only a remainder: the number is in (0, 10^{exp_of_next})
        if round_up_if_rem && rem {
            let mut u = from_u32(1);
            // 1 ulp at the last place of a ND-digit number whose leading place is exp - i,
            // but i == len, so the value is < 10^{exp - (len as i32) + ?}. Caller handles this.
            u.exp = exp - digs.len() as i32;
            // value < 10^{exp - len + 1}? Let's not use this path.
            return u;
        }
        return zero();
    }
    d.zero = false;
    d.exp = exp - i as i32;
    let mut carry_up = false;
    for j in 0..ND {
        if i + j < digs.len() {
            d.dig[j] = digs[i + j];
        }
    }
    let truncated = i + ND < digs.len() && digs[i + ND..].iter().any(|&x| x != 0);
    if round_up_if_rem && (truncated || (i + ND >= digs.len() && rem) || (i + ND < digs.len() && rem)) {
        carry_up = truncated || rem || digs.get(i + ND).copied().unwrap_or(0) > 0;
        // if we copied exactly ND digits and there is anything beyond, round up
        if i + ND < digs.len() {
            carry_up = rem || digs[i + ND..].iter().any(|&x| x != 0);
        } else {
            carry_up = rem;
        }
    }
    if carry_up {
        d = add_ulp(d);
    }
    norm(d)
}

fn add_ulp(mut d: Dec) -> Dec {
    if d.zero {
        let mut u = from_u32(1);
        u.exp = 1 - ND as i32;
        return u;
    }
    let mut c = 1u8;
    for i in (0..ND).rev() {
        let s = d.dig[i] + c;
        if s >= 10 {
            d.dig[i] = s - 10;
            c = 1;
        } else {
            d.dig[i] = s;
            c = 0;
            break;
        }
    }
    if c == 1 {
        let mut nd = [0u8; ND];
        nd[0] = 1;
        d.dig = nd;
        d.exp += 1;
    }
    d
}

fn cmp(a: &Dec, b: &Dec) -> i32 {
    match (a.zero, b.zero) {
        (true, true) => return 0,
        (true, false) => return -1,
        (false, true) => return 1,
        _ => {}
    }
    if a.exp != b.exp {
        return if a.exp < b.exp { -1 } else { 1 };
    }
    for i in 0..ND {
        if a.dig[i] != b.dig[i] {
            return if a.dig[i] < b.dig[i] { -1 } else { 1 };
        }
    }
    0
}

fn align_add(a: &Dec, b: &Dec) -> (Dec, Dec) {
    // exact lower and upper bounds for a+b, both nonnegative
    if a.zero {
        return (*b, *b);
    }
    if b.zero {
        return (*a, *a);
    }
    let (big, small) = if a.exp > b.exp || (a.exp == b.exp && cmp(a, b) >= 0) {
        (a, b)
    } else {
        (b, a)
    };
    let shift = (big.exp - small.exp) as usize;
    if shift >= ND + 2 {
        let mut hi = *big;
        hi = add_ulp(hi);
        return (*big, hi);
    }
    let mut digs = vec![0u8; shift + ND + 2];
    for i in 0..ND {
        digs[i] = big.dig[i];
    }
    let mut rem = false;
    for i in 0..ND {
        let pos = shift + i;
        if pos < digs.len() {
            let s = digs[pos] as u16 + small.dig[i] as u16;
            digs[pos] = (s % 10) as u8;
            let mut c = s / 10;
            let mut k = pos;
            while c > 0 {
                if k == 0 {
                    digs.insert(0, c as u8);
                    c = 0;
                    // inserting at front increases the exponent; handle below by tracking extra
                    // This path is messy if carry propagates past the leading digit.
                    // Redo with an explicit carry array instead.
                    break;
                }
                k -= 1;
                let s2 = digs[k] as u16 + c;
                digs[k] = (s2 % 10) as u8;
                c = s2 / 10;
            }
        } else {
            if small.dig[i] != 0 {
                rem = true;
            }
        }
    }
    // The insert path above is not reliable. Use the careful version.
    let _ = (digs, rem);
    add_careful(big, small)
}

fn add_careful(a: &Dec, b: &Dec) -> (Dec, Dec) {
    if a.zero && b.zero {
        return (zero(), zero());
    }
    if a.zero {
        return (*b, *b);
    }
    if b.zero {
        return (*a, *a);
    }
    let exp = a.exp.max(b.exp);
    // sum digits relative to place 10^exp, with ND+4 guard digits
    let guard = ND + 4;
    let mut acc = vec![0u16; guard + 1];
    fn scatter(acc: &mut [u16], d: &Dec, exp: i32) {
        for i in 0..ND {
            let place = (exp - (d.exp - i as i32)) as isize;
            if place < 0 {
                // digit above the leading place: should not happen if exp >= d.exp
                continue;
            }
            if (place as usize) < acc.len() {
                acc[place as usize] += d.dig[i] as u16;
            }
        }
    }
    scatter(&mut acc, a, exp);
    scatter(&mut acc, b, exp);
    // any contribution of a or b below the guard is a positive remainder < 1 ulp of the last guard digit
    let mut lost = false;
    for d in [a, b] {
        for i in 0..ND {
            let place = exp - (d.exp - i as i32);
            if place >= guard as i32 && d.dig[i] != 0 {
                lost = true;
            }
        }
    }
    let mut carry = 0u16;
    for i in (0..acc.len()).rev() {
        let s = acc[i] + carry;
        acc[i] = s % 10;
        carry = s / 10;
    }
    // carry into a new leading digit
    let mut digits: Vec<u8> = Vec::new();
    let mut exp_out = exp;
    if carry > 0 {
        digits.push(carry as u8);
        exp_out += 1;
    }
    for v in acc.iter() {
        digits.push(*v as u8);
    }
    // lower: truncate to ND digits after the first nonzero
    let lo = take_digits(&digits, exp_out, false, false);
    let hi = take_digits(&digits, exp_out, true, lost);
    (lo, hi)
}

fn take_digits(digits: &[u8], exp_of_first: i32, round_up: bool, extra_rem: bool) -> Dec {
    let mut i = 0;
    while i < digits.len() && digits[i] == 0 {
        i += 1;
    }
    if i == digits.len() {
        return zero();
    }
    let mut d = zero();
    d.zero = false;
    d.exp = exp_of_first - i as i32;
    for j in 0..ND {
        if i + j < digits.len() {
            d.dig[j] = digits[i + j];
        }
    }
    let more = extra_rem || digits[i + ND.min(digits.len().saturating_sub(i))..].iter().any(|&x| x != 0) && i + ND < digits.len();
    let beyond = if i + ND < digits.len() {
        digits[i + ND..].iter().any(|&x| x != 0) || extra_rem
    } else {
        extra_rem
    };
    if round_up && beyond {
        d = add_ulp(d);
    }
    let _ = more;
    norm(d)
}

fn sub_pos(a: &Dec, b: &Dec) -> (Dec, Dec) {
    // requires a >= b >= 0. returns outward bounds for a - b
    if cmp(a, b) < 0 {
        panic!("sub_pos: a < b");
    }
    if b.zero {
        return (*a, *a);
    }
    if cmp(a, b) == 0 {
        return (zero(), zero());
    }
    let exp = a.exp;
    let guard = ND + 4;
    let mut acc = vec![0i32; guard + 1];
    for i in 0..ND {
        let place = (exp - (a.exp - i as i32)) as usize;
        if place < acc.len() {
            acc[place] += a.dig[i] as i32;
        }
    }
    let mut lost = false; // positive amount of b that fell off the guard (so we subtracted too little)
    for i in 0..ND {
        let place = exp - (b.exp - i as i32);
        if place < 0 {
            panic!("sub digit above leading");
        }
        if place >= guard as i32 {
            if b.dig[i] != 0 {
                lost = true;
            }
        } else {
            acc[place as usize] -= b.dig[i] as i32;
        }
    }
    // borrow
    for i in (0..acc.len()).rev() {
        if acc[i] < 0 {
            let borrow = (-acc[i] + 9) / 10;
            acc[i] += borrow * 10;
            if i == 0 {
                panic!("sub borrow past top");
            }
            acc[i - 1] -= borrow;
        }
    }
    let digits: Vec<u8> = acc.iter().map(|&v| v as u8).collect();
    // We may have subtracted too little if lost, so the computed value is an UPPER bound
    // of the true difference (true = computed - lost_amount, 0 < lost_amount < 10^{exp-guard+1}).
    // lower = computed - 1 ulp of the truncated result if lost, else computed truncated down
    // upper = computed truncated up
    if lost {
        let hi = take_digits(&digits, exp, true, false);
        // subtract one ulp at guard level from digits then truncate down
        let mut digs = digits.clone();
        let mut k = digs.len() - 1;
        loop {
            if digs[k] > 0 {
                digs[k] -= 1;
                break;
            }
            digs[k] = 9;
            if k == 0 {
                break;
            }
            k -= 1;
        }
        let lo = take_digits(&digs, exp, false, false);
        (lo, hi)
    } else {
        let lo = take_digits(&digits, exp, false, false);
        let hi = take_digits(&digits, exp, false, false);
        (lo, hi)
    }
}

fn mul_pos(a: &Dec, b: &Dec) -> (Dec, Dec) {
    if a.zero || b.zero {
        return (zero(), zero());
    }
    // full product of digit sequences
    let mut acc = vec![0u32; ND + ND + 1];
    for i in 0..ND {
        for j in 0..ND {
            acc[i + j] += a.dig[i] as u32 * b.dig[j] as u32;
        }
    }
    for k in (1..acc.len()).rev() {
        let c = acc[k] / 10;
        acc[k] %= 10;
        acc[k - 1] += c;
    }
    // leading place: 10^{a.exp + b.exp} times dig[0]*dig[0] which sits at acc[0]
    // but acc[0] may be >= 10
    let mut digits: Vec<u8> = Vec::new();
    let mut exp = a.exp + b.exp;
    if acc[0] >= 10 {
        digits.push((acc[0] / 10) as u8);
        digits.push((acc[0] % 10) as u8);
        exp += 1;
        for v in acc.iter().skip(1) {
            digits.push(*v as u8);
        }
    } else {
        for v in acc.iter() {
            digits.push(*v as u8);
        }
    }
    let lo = take_digits(&digits, exp, false, false);
    let hi = take_digits(&digits, exp, true, false);
    // if the product fits exactly in the digits we stored (2*ND digits) and take_digits
    // sees beyond ND, hi rounds up iff there is a nonzero tail. lo truncates. Exact if tail is 0,
    // in which case lo == hi. Good.
    (lo, hi)
}

fn div_pos(a: &Dec, b: &Dec) -> (Dec, Dec) {
    if b.zero {
        panic!("div by zero");
    }
    if a.zero {
        return (zero(), zero());
    }
    // long division of significands, producing ND+2 digits
    let mut rem = vec![0u8; ND + 1];
    // rem starts as 0; we generate digits one by one
    let mut quot = vec![0u8; ND + 3];
    // Process a's digits followed by zeros.
    let mut ai = 0;
    for qpos in 0..ND + 3 {
        // shift rem left by 1 and bring next digit
        let mut carry = 0u16;
        // actually rem is a base-10 integer; multiply by 10 and add next digit
        let next = if ai < ND { a.dig[ai] } else { 0 };
        ai += 1;
        let mut new_rem = vec![0u8; rem.len() + 1];
        // rem * 10 + next
        let mut c = next as u16;
        for i in (0..rem.len()).rev() {
            let s = rem[i] as u16 * 10 + c;
            // this is wrong: multiplying the whole rem by 10 is a shift
            let _ = s;
        }
        // shift
        new_rem.clear();
        new_rem.push(0); // placeholder, we'll rebuild
        let mut shifted = vec![0u8; 0];
        let mut carry2 = next as u16;
        // interpret rem as big-endian digit list
        let mut tmp = rem.clone();
        tmp.push(0);
        // tmp currently is old rem with a trailing 0, then add next into the last place: that's *10 + next
        // old rem digits big-endian, last is least significant
        if tmp.len() >= 1 {
            let n = tmp.len();
            tmp[n - 1] = next;
        }
        // Now tmp = old_rem * 10 + next, but old rem's least digit was shifted into 10s and we overwrote the new ones with next.
        // Let's do it cleanly:
        let _ = (carry, carry2, shifted);
        break;
    }
    let _ = (rem, quot);
    div_long(a, b)
}

fn div_long(a: &Dec, b: &Dec) -> (Dec, Dec) {
    // Integer division of (digits of a) / (digits of b), both ND digits, producing a quotient
    // with ND+2 digits and a remainder flag.
    // Value a/b = (Sa / Sb) * 10^{a.exp - b.exp}, Sa, Sb in [10^{ND-1}, 10^{ND}).
    let mut cur = vec![0u8; 1];
    let bdig: Vec<u8> = b.dig.to_vec();
    let mut quot: Vec<u8> = Vec::new();
    let mut started = false;
    let total_in = ND + ND + 2;
    for step in 0..total_in {
        let bring = if step < ND { a.dig[step] } else { 0 };
        cur.push(bring);
        // trim leading zeros in cur
        while cur.len() > 1 && cur[0] == 0 {
            cur.remove(0);
        }
        // find largest qdigit such that qdigit * bdig <= cur
        let mut qdigit = 0u8;
        for trial in (0..10).rev() {
            if leq_mul(&bdig, trial, &cur) {
                qdigit = trial;
                break;
            }
        }
        if qdigit > 0 || started {
            quot.push(qdigit);
            started = true;
            cur = sub_mul(&cur, &bdig, qdigit);
        } else if step >= ND - 1 {
            // keep leading zeros of the fractional quotient once we passed the integer digit
            quot.push(0);
            started = true;
        }
    }
    let rem_nonzero = cur.iter().any(|&x| x != 0);
    // quot digits: the first digit corresponds to place 10^{a.exp - b.exp}
    // because Sa/Sb is order 1, and we brought ND digits of a before producing the units digit
    // of Sa/Sb. Let's count.
    // After processing ND digits of a (steps 0..ND-1), cur = Sa, and the quotient digits produced
    // so far form floor(Sa/Sb), which is 1 digit (1..9) possibly with the "started" logic.
    // This is getting too fragile. Use a counted version below.
    let _ = (quot, rem_nonzero);
    div_counted(a, b)
}

fn leq_mul(b: &[u8], q: u8, cur: &[u8]) -> bool {
    if q == 0 {
        return true;
    }
    let mut prod = vec![0u8; b.len() + 1];
    let mut c = 0u16;
    for i in (0..b.len()).rev() {
        let s = b[i] as u16 * q as u16 + c;
        prod[i + 1] = (s % 10) as u8;
        c = s / 10;
    }
    prod[0] = c as u8;
    while prod.len() > 1 && prod[0] == 0 {
        prod.remove(0);
    }
    cmp_digits(&prod, cur) <= 0
}

fn cmp_digits(a: &[u8], b: &[u8]) -> i32 {
    let mut aa = a;
    let mut bb = b;
    while aa.len() > 1 && aa[0] == 0 {
        aa = &aa[1..];
    }
    while bb.len() > 1 && bb[0] == 0 {
        bb = &bb[1..];
    }
    if aa.len() != bb.len() {
        return if aa.len() < bb.len() { -1 } else { 1 };
    }
    for i in 0..aa.len() {
        if aa[i] != bb[i] {
            return if aa[i] < bb[i] { -1 } else { 1 };
        }
    }
    0
}

fn sub_mul(cur: &[u8], b: &[u8], q: u8) -> Vec<u8> {
    if q == 0 {
        return cur.to_vec();
    }
    let mut prod = vec![0u8; b.len() + 1];
    let mut c = 0u16;
    for i in (0..b.len()).rev() {
        let s = b[i] as u16 * q as u16 + c;
        prod[i + 1] = (s % 10) as u8;
        c = s / 10;
    }
    prod[0] = c as u8;
    // subtract prod from cur, both big-endian, cur >= prod
    let n = cur.len().max(prod.len());
    let mut acc = vec![0i32; n];
    for i in 0..cur.len() {
        acc[n - cur.len() + i] += cur[i] as i32;
    }
    for i in 0..prod.len() {
        acc[n - prod.len() + i] -= prod[i] as i32;
    }
    for i in (0..n).rev() {
        if acc[i] < 0 {
            let br = (-acc[i] + 9) / 10;
            acc[i] += br * 10;
            acc[i - 1] -= br;
        }
    }
    let mut out: Vec<u8> = acc.iter().map(|&v| v as u8).collect();
    while out.len() > 1 && out[0] == 0 {
        out.remove(0);
    }
    out
}

fn div_counted(a: &Dec, b: &Dec) -> (Dec, Dec) {
    // Produce ND+2 quotient digits of Sa/Sb, first digit's place is 10^0 in Sa/Sb
    // (Sa and Sb have the same number of digits, so floor(Sa/Sb) is a single digit 1..9,
    // and the first quotient digit is the 10^0 place).
    let bdig: Vec<u8> = b.dig.to_vec();
    let mut cur: Vec<u8> = vec![0];
    let mut quot: Vec<u8> = Vec::with_capacity(ND + 2);
    for step in 0..(ND + ND + 2) {
        let bring = if step < ND { a.dig[step] } else { 0 };
        if cur.len() == 1 && cur[0] == 0 {
            cur.clear();
        }
        cur.push(bring);
        let mut qdigit = 0u8;
        for trial in (0..10).rev() {
            if leq_mul(&bdig, trial, &cur) {
                qdigit = trial;
                break;
            }
        }
        quot.push(qdigit);
        cur = sub_mul(&cur, &bdig, qdigit);
        if step + 1 == ND && quot.len() != ND {
            // not used
        }
    }
    let rem_nonzero = cur.iter().any(|&x| x != 0);
    // quot[0] was produced after bringing a.dig[0], at which point cur has 1 digit and b has ND digits,
    // so quot[0] is almost always 0. The units digit of Sa/Sb is quot[ND-1].
    // Place of quot[k] is 10^{ND-1-k} relative to Sa/Sb.
    // Value (Sa/Sb) = sum quot[k] * 10^{ND-1-k}   plus a fraction if we have more digits.
    // We generated ND+ND+2 digits. The first ND digits are the integer digits of Sa
    // divided step by step; quot[ND-1] is the 10^0 place.
    // So the leading significant digit is the first nonzero among quot.
    // Place of quot[0] is 10^{ND-1}. That seems too high: after 1 digit brought, quotient digit is 0
    // and its place isn't 10^{ND-1}.
    //
    // Recount. Standard long division of an ND-digit number by an ND-digit number:
    // we do not emit a digit until we have brought enough digits.
    // My loop emits a digit every step, including leading zeros.
    // After ND steps, we have emitted ND digits, and the last of them is the units digit.
    // So quot[ND-1] has place 10^0, quot[ND-2] has place 10^1, ..., quot[0] has place 10^{ND-1}.
    // But those leading digits are 0. The scientific exponent of Sa/Sb is the place of the
    // first nonzero quotient digit.
    //
    // Then extra digits quot[ND], quot[ND+1], ... are fractional places 10^{-1}, 10^{-2}, ...
    //
    // Relative to the real value a/b = (Sa/Sb) * 10^{a.exp-b.exp}, the place of quot[k] is
    // 10^{a.exp - b.exp + (ND-1-k)}.
    let exp_of_quot0 = a.exp - b.exp + (ND as i32 - 1);
    let lo = take_digits(&quot, exp_of_quot0, false, false);
    let hi = take_digits(&quot, exp_of_quot0, true, rem_nonzero);
    (norm(lo), norm(hi))
}

fn iv_point(d: Dec) -> Iv {
    Iv { lo: d, hi: d }
}

fn iv_add(a: Iv, b: Iv) -> Iv {
    let (lo, _) = add_careful(&a.lo, &b.lo);
    let (_, hi) = add_careful(&a.hi, &b.hi);
    // add_careful already returns outward bounds of each endpoint sum.
    // lo of sum >= lo of (alo+blo) which is the first component.
    Iv { lo, hi }
}

fn iv_mul(a: Iv, b: Iv) -> Iv {
    let (lo, _) = mul_pos(&a.lo, &b.lo);
    let (_, hi) = mul_pos(&a.hi, &b.hi);
    Iv { lo, hi }
}

fn iv_div(a: Iv, b: Iv) -> Iv {
    if is_zero(&b.lo) {
        panic!("iv_div lower zero");
    }
    let (lo, _) = div_pos(&a.lo, &b.hi);
    let (_, hi) = div_pos(&a.hi, &b.lo);
    Iv { lo, hi }
}

fn iv_sub(a: Iv, b: Iv) -> Iv {
    // a - b, requires a.lo >= b.hi
    let (lo, _) = sub_pos(&a.lo, &b.hi);
    let (_, hi) = sub_pos(&a.hi, &b.lo);
    Iv { lo, hi }
}

fn pow_u(base: Iv, mut n: u32) -> Iv {
    let mut r = iv_point(from_u32(1));
    let mut b = base;
    if n == 0 {
        return r;
    }
    while n > 0 {
        if n & 1 == 1 {
            r = iv_mul(r, b);
        }
        n >>= 1;
        if n > 0 {
            b = iv_mul(b, b);
        }
    }
    r
}

fn fmt(d: &Dec, digits: usize) -> String {
    if d.zero {
        return "0".to_string();
    }
    let n = digits.min(ND);
    let mut s = format!("{}", d.dig[0]);
    s.push('.');
    for i in 1..n {
        s.push((b'0' + d.dig[i]) as char);
    }
    s.push_str(&format!("e{}", d.exp));
    s
}

fn fmt_iv(v: &Iv, digits: usize) -> String {
    format!("[{}, {}]", fmt(&v.lo, digits), fmt(&v.hi, digits))
}

fn contains_one(v: &Iv) -> bool {
    let one = from_u32(1);
    cmp(&v.lo, &one) <= 0 && cmp(&one, &v.hi) <= 0
}

fn le_iv(a: &Iv, b: &Iv) -> bool {
    // a.hi <= b.lo
    cmp(&a.hi, &b.lo) <= 0
}

// ---------- series: exp, ln, Bessel ----------

fn iv_scale_int(v: Iv, n: u32) -> Iv {
    // multiply by integer n, outward via from_u32 * 
    iv_mul(v, iv_point(from_u32(n)))
}

fn series_exp_unit(r: Dec) -> Iv {
    // 0 <= r < 1, outward bounds for exp(r)
    // term starts at 1
    let mut sum_lo = from_u32(1);
    let mut sum_hi = from_u32(1);
    let mut term = iv_point(from_u32(1));
    let rv = iv_point(r);
    for k in 1..80 {
        term = iv_div(iv_mul(term, rv), iv_point(from_u32(k)));
        let (lo, _) = add_careful(&sum_lo, &term.lo);
        let (_, hi) = add_careful(&sum_hi, &term.hi);
        sum_lo = lo;
        sum_hi = hi;
        // stop when term is below 10^{-ND-2} relative to 1, i.e. exp < -ND
        if !term.hi.zero && term.hi.exp < -(ND as i32) - 2 {
            // remainder < term * (1 + r/(k+1) + ...) < term * (1 / (1 - 1/(k+1))) = term * (k+1)/k
            // since r < 1. Add that to the upper bound.
            let extra = iv_mul(term, iv_div(iv_point(from_u32(k + 1)), iv_point(from_u32(k))));
            let (_, hi2) = add_careful(&sum_hi, &extra.hi);
            sum_hi = hi2;
            break;
        }
    }
    Iv { lo: sum_lo, hi: sum_hi }
}

fn exp_pos(x: Dec) -> Iv {
    // exp(x) for x >= 0
    if x.zero {
        return iv_point(from_u32(1));
    }
    // floor(x)
    let n = floor_nonneg(&x);
    let (r_lo, r_hi) = if n == 0 {
        (x, x)
    } else {
        sub_pos(&x, &from_u32(n))
    };
    // r should be exact if x is a short decimal; still bracket
    let er = if cmp(&r_lo, &r_hi) == 0 && !r_hi.zero {
        series_exp_unit(r_lo)
    } else if r_hi.zero {
        iv_point(from_u32(1))
    } else {
        // conservative: series at r_hi for upper, series at r_lo for lower
        let lo = series_exp_unit(r_lo).lo;
        let hi = series_exp_unit(r_hi).hi;
        Iv { lo, hi }
    };
    if n == 0 {
        return er;
    }
    let e = series_exp_unit(from_u32(1));
    let en = pow_u(e, n);
    iv_mul(en, er)
}

fn floor_nonneg(x: &Dec) -> u32 {
    if x.zero || x.exp < 0 {
        return 0;
    }
    let mut n: u32 = 0;
    let digits = (x.exp as usize) + 1;
    for i in 0..digits {
        n = n.saturating_mul(10);
        if i < ND {
            n += x.dig[i] as u32;
        }
    }
    n
}

fn expm1_pos(x: Dec) -> Iv {
    // exp(x) - 1 for x > 0 small or moderate, via series sum_{m>=1} x^m/m!
    if x.zero {
        return iv_point(zero());
    }
    let xv = iv_point(x);
    let mut term = xv;
    let mut sum_lo = term.lo;
    let mut sum_hi = term.hi;
    for k in 2..90 {
        term = iv_div(iv_mul(term, xv), iv_point(from_u32(k)));
        let (lo, _) = add_careful(&sum_lo, &term.lo);
        let (_, hi) = add_careful(&sum_hi, &term.hi);
        sum_lo = lo;
        sum_hi = hi;
        if !term.hi.zero && term.hi.exp < x.exp - (ND as i32) - 4 {
            let extra = iv_mul(
                term,
                iv_div(iv_point(from_u32(k + 1)), iv_point(from_u32(k))),
            );
            let (_, hi2) = add_careful(&sum_hi, &extra.hi);
            sum_hi = hi2;
            break;
        }
    }
    Iv { lo: sum_lo, hi: sum_hi }
}

fn ln_series_1_2(s: Dec) -> Iv {
    // ln(s) for s in [1, 2], via 2 sum z^{2k+1}/(2k+1), z=(s-1)/(s+1)
    let one = from_u32(1);
    if cmp(&s, &one) == 0 {
        return iv_point(zero());
    }
    let (sm1_lo, sm1_hi) = sub_pos(&s, &one);
    let (sp1_lo, sp1_hi) = add_careful(&s, &one);
    let z = Iv {
        lo: div_pos(&sm1_lo, &sp1_hi).0,
        hi: div_pos(&sm1_hi, &sp1_lo).1,
    };
    // powers of z
    let mut zpow = z; // z^1
    let mut sum = z; // first term k=0, divided by 1
    let mut add_more = true;
    let mut k = 0u32;
    while add_more && k < 200 {
        k += 1;
        // multiply by z^2 / (2k+1) * (2(k-1)+1) relative to previous term which was z^{2k-1}/(2k-1)
        let prev_den = 2 * (k - 1) + 1;
        let den = 2 * k + 1;
        zpow = iv_mul(zpow, iv_mul(z, z));
        let term = iv_div(iv_mul(zpow, iv_point(from_u32(prev_den))), iv_point(from_u32(den)));
        // The recurrence above is wrong on the first iteration's prev factor.
        // Recompute term directly every time would be cleaner. Break and use direct loop.
        let _ = term;
        break;
    }
    let _ = (sum, zpow);
    ln_series_direct(z)
}

fn ln_series_direct(z: Iv) -> Iv {
    // 2 * sum_{k=0} z^{2k+1} / (2k+1)
    let mut p = z; // z^{2k+1}
    let mut sum_lo = zero();
    let mut sum_hi = zero();
    for k in 0..120 {
        let den = 2 * k + 1;
        let term = iv_div(p, iv_point(from_u32(den)));
        let (lo, _) = add_careful(&sum_lo, &term.lo);
        let (_, hi) = add_careful(&sum_hi, &term.hi);
        sum_lo = lo;
        sum_hi = hi;
        if !term.hi.zero && term.hi.exp < -(ND as i32) - 4 {
            // remainder < term * z^2 / (1 - z^2) roughly < term * (1/8) / (1 - 1/9) for |z|<=1/3,
            // safer: < term_next_bound. Since z.hi <= 1/3, z^2 <= 1/9.
            let z2 = iv_mul(z, z);
            let rest = iv_div(iv_mul(term, z2), iv_sub(iv_point(from_u32(1)), z2));
            let (_, hi2) = add_careful(&sum_hi, &rest.hi);
            sum_hi = hi2;
            break;
        }
        p = iv_mul(p, iv_mul(z, z));
    }
    // times 2
    iv_add(Iv { lo: sum_lo, hi: sum_hi }, Iv { lo: sum_lo, hi: sum_hi })
}

fn ln2() -> Iv {
    ln_series_direct(iv_div(iv_point(from_u32(1)), iv_point(from_u32(3))))
}

fn ln10(ln2v: Iv) -> Iv {
    // ln(10) = ln(8*1.25) = 3 ln2 + ln(1.25)
    let three = iv_add(iv_add(ln2v, ln2v), ln2v);
    // 1.25 = 5/4
    let s = div_pos(&from_u32(5), &from_u32(4));
    // use the upper and lower; div returns a bracket, take a point inside by using lo for a
    // conservative ln on an interval
    let ln_s = ln_of_1_to_2(s.0, s.1);
    iv_add(three, ln_s)
}

fn ln_of_1_to_2(lo: Dec, hi: Dec) -> Iv {
    let a = ln_series_1_2(lo);
    let b = ln_series_1_2(hi);
    Iv { lo: a.lo, hi: b.hi }
}

fn ln_pos(x: Dec, ln2v: Iv, ln10v: Iv) -> Iv {
    if x.zero || x.exp < -100_000 {
        panic!("ln of nonpositive");
    }
    // x = m * 10^{exp} with m in [1, 10), m = significand
    // significand s in [1, 10): digits with exp 0
    let mut s = x;
    let e = x.exp;
    s.exp = 0;
    // s in [1, 10). Reduce by factors of 2 until s < 2.
    let two = from_u32(2);
    let mut k = 0u32;
    while cmp(&s, &two) >= 0 {
        let q = div_pos(&s, &two);
        // s/2 exactly?  s may not be divisible. Use the bracket.
        s = q.0; // WRONG if we need both ends. Handle interval.
        k += 1;
        if k > 4 {
            panic!("ln reduce");
        }
        let _ = q;
    }
    // Redo properly on an interval.
    let _ = (s, e, k, ln2v, ln10v);
    ln_pos2(x, ln2v, ln10v)
}

fn ln_pos2(x: Dec, ln2v: Iv, ln10v: Iv) -> Iv {
    let e = x.exp;
    let mut s_lo = x;
    let mut s_hi = x;
    s_lo.exp = 0;
    s_hi.exp = 0;
    // s in [1, 10)
    let two = from_u32(2);
    let mut k = 0u32;
    while cmp(&s_lo, &two) >= 0 {
        let q = div_pos(&s_lo, &two);
        // Since s_lo == s_hi exactly (same number), division gives a bracket of the exact half.
        s_lo = q.0;
        s_hi = q.1;
        k += 1;
    }
    // Now ln(s) with s in [s_lo, s_hi] subset (0.5, 2] after divisions... 
    // We divided only while s_lo >= 2, and each division is by 2, so before the last division s>=2
    // and after s in [1, 5) possibly if the bracket widens. With 48 digits the bracket of an
    // exact half is 1 ulp. s_hi might be slightly above 2 if we stopped? We stop when s_lo < 2.
    // s_hi could be >= 2 by 1 ulp. If so, split.
    let ln_s = if cmp(&s_hi, &two) <= 0 && cmp(&s_lo, &from_u32(1)) >= 0 {
        ln_of_1_to_2(s_lo, s_hi)
    } else if cmp(&s_lo, &two) < 0 && cmp(&s_hi, &two) > 0 {
        // bracket crosses 2: ln is increasing, ln(s_lo) lower, ln(2) upper is too big if s_hi>2
        // s_hi < 2 + few ulps. Use ln at min(s_hi, 2) if s_hi is only an ulp over... 
        // Safer to divide once more if s_hi >= 2.
        let q = div_pos(&s_hi, &two);
        let qlo = div_pos(&s_lo, &two);
        k += 1;
        ln_of_1_to_2(qlo.0, q.1)
    } else {
        panic!("ln significand out of range");
    };
    let mut out = ln_s;
    if k > 0 {
        let kln = pow_add(ln2v, k);
        out = iv_add(out, kln);
    }
    if e != 0 {
        let el = if e > 0 {
            pow_add(ln10v, e as u32)
        } else {
            // e * ln10 is negative: ln(x) = ln(s) + e ln10, e<0
            // subtract |e| * ln10
            let t = pow_add(ln10v, (-e) as u32);
            iv_sub(out, t)
        };
        if e > 0 {
            out = iv_add(out, el);
        } else {
            out = el;
        }
    }
    out
}

fn pow_add(v: Iv, n: u32) -> Iv {
    // n * v for an interval, n small
    let mut r = iv_point(zero());
    // adding zero: iv_add with zero
    r = v;
    for _ in 1..n {
        r = iv_add(r, v);
    }
    if n == 0 {
        return iv_point(zero());
    }
    r
}

fn bessel_i(n: u32, x: Dec) -> Iv {
    // I_n(x) = sum_m (x/2)^{2m+n} / (m! (m+n)!)
    let half = div_pos(&x, &from_u32(2));
    let xh = Iv { lo: half.0, hi: half.1 };
    // term_0 = (x/2)^n / n!
    let mut p = iv_point(from_u32(1));
    for _ in 0..n {
        p = iv_mul(p, xh);
    }
    let mut fact = iv_point(from_u32(1));
    for k in 1..=n {
        fact = iv_mul(fact, iv_point(from_u32(k)));
    }
    let mut term = if n == 0 { iv_point(from_u32(1)) } else { iv_div(p, fact) };
    let mut sum_lo = term.lo;
    let mut sum_hi = term.hi;
    for m in 0..200 {
        // multiply term by (x/2)^2 / ((m+1) (m+n+1))
        let den = iv_mul(
            iv_point(from_u32(m + 1)),
            iv_point(from_u32(m + n + 1)),
        );
        term = iv_div(iv_mul(term, iv_mul(xh, xh)), den);
        let (lo, _) = add_careful(&sum_lo, &term.lo);
        let (_, hi) = add_careful(&sum_hi, &term.hi);
        sum_lo = lo;
        sum_hi = hi;
        if !term.hi.zero && !sum_lo.zero && term.hi.exp < sum_lo.exp - (ND as i32) - 2 {
            let extra = iv_mul(term, iv_point(from_u32(2))); // remainder < 2 * next once ratio < 1/2
            let (_, hi2) = add_careful(&sum_hi, &extra.hi);
            sum_hi = hi2;
            break;
        }
    }
    Iv { lo: sum_lo, hi: sum_hi }
}

fn bessel_ratio(n: u32, x: Dec, i1: Iv) -> Iv {
    if n == 1 {
        return iv_point(from_u32(1));
    }
    iv_div(bessel_i(n, x), i1)
}

struct Globals {
    ln2: Iv,
    ln10: Iv,
}

fn log_iv(v: Iv, g: &Globals) -> Iv {
    let lo = ln_pos2(v.lo, g.ln2, g.ln10);
    let hi = ln_pos2(v.hi, g.ln2, g.ln10);
    Iv { lo: lo.lo, hi: hi.hi }
}

fn c_of(kappa: Iv, g: &Globals) -> Iv {
    // c = ln(2/y) - ln(1+y^2) - (17/25) kappa, y = exp(kappa)-1
    // Use the upper endpoint of kappa for an upper bound of c (c is decreasing),
    // and the lower endpoint for a lower bound. Compute each endpoint as a tight bracket
    // of c(point) by evaluating the expression outward, then since we pass a point
    // interval that is already the true kappa bracket, monotonicity:
    // c(kappa) in [c_lower(khi), c_upper(klo)] only if we evaluate carefully.
    // Direct outward evaluation on the interval is NOT valid because the expression is
    // not a composition of monotone operations in a way iv_sub handles if inputs are wide.
    // Evaluate at the two endpoints.
    let cl = c_at(kappa.lo, g);
    let ch = c_at(kappa.hi, g);
    // c decreasing: c(khi) <= c(kappa) <= c(klo)
    Iv { lo: ch.lo, hi: cl.hi }
}

fn c_at(k: Dec, g: &Globals) -> Iv {
    let y = expm1_pos(k);
    let two_over_y = iv_div(iv_point(from_u32(2)), y);
    let ln_toy = log_iv(two_over_y, g);
    let y2 = iv_mul(y, y);
    let one_y2 = iv_add(iv_point(from_u32(1)), y2);
    let ln_oy = log_iv(one_y2, g);
    let diff = iv_sub(ln_toy, ln_oy);
    let coeff = iv_div(iv_point(from_u32(17)), iv_point(from_u32(25)));
    let loss = iv_mul(coeff, iv_point(k));
    iv_sub(diff, loss)
}

fn weight_table(beta: Dec, kmax: u32) -> Vec<Iv> {
    let i1 = bessel_i(1, beta);
    let mut w = Vec::with_capacity(kmax as usize);
    for k in 1..=kmax {
        if k == 1 {
            w.push(iv_point(from_u32(1)));
        } else {
            w.push(iv_div(bessel_i(k, beta), i1));
        }
    }
    w
}

fn sectors_from(w: &[Iv], area: u32) -> (Iv, Iv) {
    // A_e = sum w_k^{area} over k ≡ e+1 (mod 2). I_k decreases in k, so the
    // weights decrease. A term may be far below the other sector and still be
    // the leading term of its own sector; dropping it would make that sector
    // zero. Skip a parity only after it already has a positive lower bound and
    // the next term is smaller than that sum by more than ND+8 digits. The
    // omitted tail is charged to the upper endpoint only.
    let mut a0 = iv_point(zero());
    let mut a1 = iv_point(zero());
    let mut done0 = false;
    let mut done1 = false;
    for (i, wk) in w.iter().enumerate() {
        let k = (i + 1) as u32;
        let odd = k % 2 == 1;
        if (odd && done0) || (!odd && done1) {
            continue;
        }
        if is_zero(&wk.lo) || is_zero(&wk.hi) {
            if odd {
                done0 = true;
            } else {
                done1 = true;
            }
            if done0 && done1 {
                break;
            }
            continue;
        }
        let sector_lo = if odd { &a0.lo } else { &a1.lo };
        if !is_zero(sector_lo) {
            // w < 10^{exp+1}, so w^area < 10^{(exp+1)*area}.
            let term_exp_hi = (wk.hi.exp as i64 + 1).saturating_mul(area as i64);
            let sum_exp = sector_lo.exp as i64;
            if term_exp_hi < sum_exp - (ND as i64) - 8 {
                // At most kmax later terms, each smaller than 10^{term_exp_hi}.
                // 100 * 10^{sum_exp - ND - 8} < 10^{sum_exp - ND - 4}.
                let mut bump = from_u32(1);
                bump.exp = (sum_exp - (ND as i64) - 4) as i32;
                if odd {
                    let (_, hi) = add_careful(&a0.hi, &bump);
                    a0.hi = hi;
                    done0 = true;
                } else {
                    let (_, hi) = add_careful(&a1.hi, &bump);
                    a1.hi = hi;
                    done1 = true;
                }
                if done0 && done1 {
                    break;
                }
                continue;
            }
        }
        let t = pow_u(*wk, area);
        if odd {
            a0 = iv_add(a0, t);
        } else {
            a1 = iv_add(a1, t);
        }
    }
    (a0, a1)
}

fn kappa_of(a0: Iv, a1: Iv, b0: Iv, b1: Iv, g: &Globals) -> Option<Iv> {
    let za = iv_add(a0, a1);
    let zb = iv_add(b0, b1);
    // kappa = ln(za^2 / zb) = 2 ln za - ln zb.
    // If the outward bracket does not lie above zero, the difference is smaller
    // than the working precision or is not positive. Those cases are skipped.
    let lza = log_iv(za, g);
    let lzb = log_iv(zb, g);
    let two = iv_add(lza, lza);
    if cmp(&two.lo, &lzb.hi) < 0 {
        return None;
    }
    Some(iv_sub(two, lzb))
}

fn upper_diff(a: Iv, b: Iv) -> Option<Dec> {
    // Upper bound of a - b. Requires a.hi >= b.lo; otherwise the difference is negative.
    if cmp(&a.hi, &b.lo) < 0 {
        return None;
    }
    Some(sub_pos(&a.hi, &b.lo).1)
}

fn main() -> ExitCode {
    let g = Globals {
        ln2: ln2(),
        ln10: {
            // temporary, filled after ln2 exists; construct properly below
            iv_point(zero())
        },
    };
    let ln2v = ln2();
    let ln10v = ln10(ln2v);
    let g = Globals { ln2: ln2v, ln10: ln10v };

    println!("precision_digits {}", ND);
    println!("ln2 {}", fmt_iv(&g.ln2, 20));
    let e1 = series_exp_unit(from_u32(1));
    println!("exp1 {}", fmt_iv(&e1, 20));

    // Bessel identity (I0 - I2) * beta / (2 I1) = 1 at beta = 1 and beta = 5.
    for b in [1u32, 5u32] {
        let beta = from_u32(b);
        let i0 = bessel_i(0, beta);
        let i1 = bessel_i(1, beta);
        let i2 = bessel_i(2, beta);
        let diff = iv_sub(i0, i2);
        let num = iv_mul(diff, iv_point(beta));
        let den = iv_mul(iv_point(from_u32(2)), i1);
        let id = iv_div(num, den);
        println!("bessel_identity beta {} {}", b, fmt_iv(&id, 20));
        if !contains_one(&id) {
            println!("FAIL identity");
            return ExitCode::from(1);
        }
    }

    // exp(ln 2) brackets 2, ln(exp 1) brackets 1? ln(e) = 1. Check ln(2)* comparison and c constants.
    let two = from_u32(2);
    let ln_two_again = ln_pos2(two, g.ln2, g.ln10);
    println!("ln_of_2 {}", fmt_iv(&ln_two_again, 20));

    let k19 = div_pos(&from_u32(1), &from_u32(19));
    let k45 = div_pos(&from_u32(1), &from_u32(45));
    let c19 = c_of(Iv { lo: k19.0, hi: k19.1 }, &g);
    let c45 = c_of(Iv { lo: k45.0, hi: k45.1 }, &g);
    println!("c(1/19) {}", fmt_iv(&c19, 24));
    println!("c(1/45) {}", fmt_iv(&c45, 24));
    let c45_minus = iv_sub(c45, Iv { lo: k45.0, hi: k45.1 });
    println!("c(1/45)-1/45 {}", fmt_iv(&c45_minus, 24));

    // 4 (1+e^{1/19}) e^{1/19}
    let ek = exp_pos(k19.1); // upper
    let ek_lo = exp_pos(k19.0);
    let eiv = Iv { lo: ek_lo.lo, hi: ek.hi };
    let one_e = iv_add(iv_point(from_u32(1)), eiv);
    let pref = iv_mul(iv_mul(iv_point(from_u32(4)), one_e), eiv);
    println!("pref9 {}", fmt_iv(&pref, 24));
    let nine = from_u32(9);
    if cmp(&pref.hi, &nine) >= 0 {
        println!("FAIL pref9");
        return ExitCode::from(1);
    }

    // X bound e^{1/19} exp(-c(1/19)) < 1. exp(-c) = 1/exp(c). Use lower c so upper 1/exp.
    let exp_c = exp_pos(c19.lo);
    let xbound = iv_div(eiv, exp_c);
    println!("xbound {}", fmt_iv(&xbound, 24));
    if cmp(&xbound.hi, &from_u32(1)) >= 0 {
        println!("FAIL xbound");
        return ExitCode::from(1);
    }

    // Rational slack of 17/20 versus the first-step loss at q = 12/95.
    // (5/6) + (29/288)*(12/95) = 1929/2280 < 17/20 = 1938/2280.
    println!("loss_num 1929 denom 2280 cap 1938");
    println!("seventeen_over_twenty_minus_loss 9/2280");

    let args: Vec<String> = env::args().skip(1).collect();
    // Default grid. Optional filter not required.
    let _ = args;

    let betas: Vec<Dec> = vec![
        div_pos(&from_u32(1), &from_u32(2)).0, // 0.5 lower; use exact bracket via Iv later
        from_u32(1),
        div_pos(&from_u32(3), &from_u32(2)).0,
        from_u32(2),
        div_pos(&from_u32(5), &from_u32(2)).0,
        from_u32(3),
        from_u32(4),
        from_u32(5),
        from_u32(7),
        from_u32(8),
        from_u32(10),
        from_u32(12),
        from_u32(14),
        from_u32(16),
        from_u32(20),
    ];
    // For non-integer beta the .0 endpoint is a lower bound. Use a point by taking a
    // short decimal that we treat via its bracket: store Iv.
    let beta_ivs: Vec<(&str, Iv)> = vec![
        ("0.5", iv_div(iv_point(from_u32(1)), iv_point(from_u32(2)))),
        ("1", iv_point(from_u32(1))),
        ("1.5", iv_div(iv_point(from_u32(3)), iv_point(from_u32(2)))),
        ("2", iv_point(from_u32(2))),
        ("2.5", iv_div(iv_point(from_u32(5)), iv_point(from_u32(2)))),
        ("3", iv_point(from_u32(3))),
        ("4", iv_point(from_u32(4))),
        ("5", iv_point(from_u32(5))),
        ("6", iv_point(from_u32(6))),
        ("7", iv_point(from_u32(7))),
        ("8", iv_point(from_u32(8))),
        ("10", iv_point(from_u32(10))),
        ("12", iv_point(from_u32(12))),
        ("14", iv_point(from_u32(14))),
        ("16", iv_point(from_u32(16))),
        ("20", iv_point(from_u32(20))),
    ];
    let _ = betas;

    let ns = [1u32, 2, 3, 4, 5, 8];
    let k19_hi = k19.1;
    println!("--- cases ---");
    println!("beta n m kappa_lo kappa_hi margin_lo margin_hi margin_over_17_25_k");
    let mut ncase = 0u32;
    let mut nhold = 0u32;
    let mut nskip = 0u32;
    let mut smallest: Option<(String, Dec)> = None;
    let mut tightest_ratio: Option<(String, Dec)> = None;

    for (bname, biv) in &beta_ivs {
        // Integer and half-integer beta used here are exact decimal points, so the
        // division bracket is a single point. Bessel weights are computed once.
        let beta = biv.lo;
        if cmp(&biv.lo, &biv.hi) != 0 {
            println!("{bname} note beta bracket width {}", fmt_iv(biv, 8));
        }
        let weights = weight_table(beta, 100);
        for &n in &ns {
            let area0 = 2 * n * n;
            let area1 = 4 * n * n;
            let (a0, a1) = sectors_from(&weights, area0);
            let (b0, b1) = sectors_from(&weights, area1);
            if is_zero(&a1.lo) || is_zero(&b1.lo) {
                println!("{bname} {n} skip empty-flux");
                nskip += 1;
                continue;
            }
            let Some(kap) = kappa_of(a0, a1, b0, b1, &g) else {
                println!("{bname} {n} skip kappa-not-resolved");
                nskip += 1;
                continue;
            };
            if kap.hi.zero || cmp(&kap.lo, &zero()) <= 0 {
                println!("{bname} {n} skip nonpositive-kappa {}", fmt_iv(&kap, 8));
                nskip += 1;
                continue;
            }
            if cmp(&kap.hi, &k19_hi) > 0 && cmp(&kap.lo, &k19_hi) > 0 {
                println!(
                    "{bname} {n} skip kappa>1/19 {}",
                    fmt(&kap.lo, 8)
                );
                nskip += 1;
                continue;
            }
            if cmp(&kap.hi, &k19_hi) > 0 {
                println!("{bname} {n} skip kappa-bracket-crosses-1/19 {}", fmt_iv(&kap, 8));
                nskip += 1;
                continue;
            }
            // too small to trust against 1 ulp accumulation
            if kap.lo.exp < -18 {
                println!("{bname} {n} skip tiny-kappa {}", fmt(&kap.lo, 6));
                nskip += 1;
                continue;
            }
            let c = c_of(kap, &g);
            let y = expm1_pos(kap.lo);
            let y_hi = expm1_pos(kap.hi);
            let yiv = Iv { lo: y.lo, hi: y_hi.hi };
            let bound = iv_mul(
                iv_div(yiv, iv_point(from_u32(2))),
                iv_add(iv_point(from_u32(1)), iv_mul(yiv, yiv)),
            );
            let rho0 = iv_div(a1, a0);
            let rho_over = iv_div(rho0, bound);
            let two_lna0 = {
                let l = log_iv(a0, &g);
                iv_add(l, l)
            };
            let k0_hi = upper_diff(two_lna0, log_iv(b0, &g));
            let k0_ok = match &k0_hi {
                Some(h) => cmp(h, &kap.lo) <= 0,
                None => false,
            };
            let floor_ok = cmp(&rho_over.hi, &from_u32(1)) <= 0;
            println!(
                "{bname} {n} rho_over_bound {} kappa0 {} {} {}",
                fmt_iv(&rho_over, 8),
                fmt(k0_hi.as_ref().unwrap_or(&zero()), 8),
                if k0_ok { "K0_OK" } else { "K0_FAIL" },
                if floor_ok { "FLOOR_OK" } else { "FLOOR_FAIL" }
            );
            if !k0_ok || !floor_ok {
                return ExitCode::from(4);
            }
            let mmax = if n <= 3 { 4 } else { 3 };
            for m in 0..=mmax {
                let area = 2 * 4u32.pow(m) * n * n;
                let (x0, x1) = if m == 0 { (a0, a1) } else { sectors_from(&weights, area) };
                if is_zero(&x0.lo) || is_zero(&x1.lo) {
                    println!("{bname} {n} {m} sector-lower-zero area {area}");
                    return ExitCode::from(5);
                }
                let neglog = log_iv(iv_div(x0, x1), &g);
                let scale = from_u32(4u32.pow(m));
                let scaled_c = iv_mul(iv_point(scale), c);
                if cmp(&neglog.lo, &scaled_c.hi) < 0 {
                    println!(
                        "{bname} {n} {m} {} {} MARGIN_NOT_POSITIVE neglog {} scaled_c {}",
                        fmt(&kap.lo, 12),
                        fmt(&kap.hi, 12),
                        fmt_iv(&neglog, 8),
                        fmt_iv(&scaled_c, 8)
                    );
                    ncase += 1;
                    if cmp(&neglog.hi, &scaled_c.lo) < 0 {
                        println!("FAIL definite");
                        return ExitCode::from(2);
                    }
                    println!("INCONCLUSIVE bracket");
                    return ExitCode::from(3);
                }
                let margin = iv_sub(neglog, scaled_c);
                let ok = cmp(&margin.lo, &zero()) > 0;
                ncase += 1;
                if ok {
                    nhold += 1;
                }
                let seventeen = iv_div(iv_point(from_u32(17)), iv_point(from_u32(25)));
                let ref_loss = iv_mul(seventeen, kap);
                let per = iv_div(margin, iv_point(scale));
                let ratio = iv_div(per, ref_loss);
                println!(
                    "{bname} {n} {m} {} {} {} {} {} {}",
                    fmt(&kap.lo, 12),
                    fmt(&kap.hi, 12),
                    fmt(&margin.lo, 12),
                    fmt(&margin.hi, 12),
                    fmt(&ratio.lo, 8),
                    if ok { "HOLD" } else { "FAIL" }
                );
                if ok {
                    let key = format!("beta {bname} n {n} m {m}");
                    let per = iv_div(margin, iv_point(scale));
                    match &smallest {
                        None => smallest = Some((key.clone(), per.lo)),
                        Some((_, s)) => {
                            if cmp(&per.lo, s) < 0 {
                                smallest = Some((key.clone(), per.lo));
                            }
                        }
                    }
                    match &tightest_ratio {
                        None => tightest_ratio = Some((key, ratio.lo)),
                        Some((_, s)) => {
                            if cmp(&ratio.lo, s) < 0 {
                                tightest_ratio = Some((key, ratio.lo));
                            }
                        }
                    }
                } else {
                    println!("FAIL margin negative");
                    return ExitCode::from(2);
                }
            }
        }
    }
    println!("cases {ncase} hold {nhold} skipped {nskip}");
    if let Some((w, v)) = &smallest {
        println!("smallest_margin_per_4m at {w} value {}", fmt(v, 12));
    }
    if let Some((w, v)) = &tightest_ratio {
        println!("smallest_margin_over_17_25_kappa at {w} value {}", fmt(v, 8));
    }
    // rho/bound at a few author-overlap points is printed by a second pass below
    println!("overlap beta=2 n=2 and beta=12 n=4 and beta=3 n=2 follow in the table");
    ExitCode::SUCCESS
}
