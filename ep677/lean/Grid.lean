import Init

namespace EP677

def block (x : Nat) : Nat → Nat
  | 0 => 1
  | k+1 => Nat.lcm (block x k) (x+(k+1))

-- Euclid's multiplicative definition of a prime, not an assumed axiom.
def IsPrime (p : Nat) : Prop :=
  1 < p ∧ ∀ a b : Nat, p ∣ a*b → p ∣ a ∨ p ∣ b

theorem member {x k i : Nat} (h : 1 ≤ i) (j : i ≤ k) :
    x+i ∣ block x k := by
  induction k with
  | zero => omega
  | succ k ih =>
    rw [block]
    by_cases e : i=k+1
    · rw [e]; exact Nat.dvd_lcm_right _ _
    · exact Nat.dvd_trans (ih (by omega)) (Nat.dvd_lcm_left _ _)

theorem powerStrip {p a b : Nat} (hp : IsPrime p) (ha : ¬p ∣ a)
    (e : Nat) (h : p^e ∣ a*b) : p^e ∣ b := by
  induction e generalizing b with
  | zero => simp
  | succ e ih =>
    rw [Nat.pow_succ] at h ⊢
    have hh : p ∣ a*b := Nat.dvd_trans (Nat.dvd_mul_left p (p^e)) h
    obtain ⟨c, hc⟩ := (hp.2 a b hh).resolve_left ha
    rw [hc, Nat.mul_comm p c, ← Nat.mul_assoc] at h
    rw [hc, Nat.mul_comm p c]
    exact Nat.mul_dvd_mul_right
      (ih (Nat.dvd_of_mul_dvd_mul_right (Nat.lt_trans (by decide) hp.1) h)) p

theorem powerLcm {p : Nat} (hp : IsPrime p) (e a b : Nat)
    (h : p^e ∣ Nat.lcm a b) : p^e ∣ a ∨ p^e ∣ b := by
  induction e generalizing a b with
  | zero => left; simp
  | succ e ih =>
    have hh := Nat.dvd_trans h (Nat.lcm_dvd (Nat.dvd_mul_right a b) (Nat.dvd_mul_left b a))
    by_cases ha : p ∣ a
    · by_cases hb : p ∣ b
      · obtain ⟨r, rfl⟩ := ha
        obtain ⟨s, rfl⟩ := hb
        have hmul : Nat.lcm (p*r) (p*s) ∣ p*Nat.lcm r s :=
          Nat.lcm_dvd (Nat.mul_dvd_mul_left p (Nat.dvd_lcm_left _ _))
            (Nat.mul_dvd_mul_left p (Nat.dvd_lcm_right _ _))
        rw [Nat.pow_succ, Nat.mul_comm (p^e) p] at h ⊢
        have H := Nat.dvd_of_mul_dvd_mul_left (Nat.lt_trans (by decide) hp.1)
          (Nat.dvd_trans h hmul)
        exact (ih r s H).imp (Nat.mul_dvd_mul_left p) (Nat.mul_dvd_mul_left p)
      · rw [Nat.mul_comm] at hh
        exact Or.inl (powerStrip hp hb _ hh)
    · exact Or.inr (powerStrip hp ha _ hh)

theorem powerHit {x p : Nat} (hp : IsPrime p) (e k : Nat) (he : 1<p^e) :
    p^e ∣ block x k ↔ ∃ i, 1 ≤ i ∧ i ≤ k ∧ p^e ∣ x+i := by
  constructor
  · induction k with
    | zero =>
      rw [block]
      intro h
      have := Nat.le_of_dvd (by decide : 0<1) h
      omega
    | succ k ih =>
      rw [block]
      intro h
      rcases powerLcm hp e _ _ h with h1|h2
      · obtain ⟨i, hi, hj, hd⟩ := ih h1
        exact ⟨i, hi, by omega, hd⟩
      · exact ⟨k+1, by omega, by omega, h2⟩
  · rintro ⟨_, hi, hj, hd⟩
    exact Nat.dvd_trans hd (member hi hj)

theorem transfer {n m p k e : Nat} (hp : IsPrime p) (he : 1<p^e)
    (h : block n k = block m k) :
    (∃ i, 1 ≤ i ∧ i ≤ k ∧ p^e ∣ n+i) ↔
    (∃ i, 1 ≤ i ∧ i ≤ k ∧ p^e ∣ m+i) := by
  rw [←powerHit hp e k he, ←powerHit hp e k he, h]

theorem uniqueHit {x k q i j : Nat} (h : k < q) (hi : i ≤ k) (hj : j ≤ k)
    (a : q ∣ x+i) (b : q ∣ x+j) : i=j := by
  by_cases h1 : i<j
  · have h2 := Nat.dvd_sub (by omega : x+i ≤ x+j) b a
    have := Nat.le_of_dvd (by omega : 0<x+j-(x+i)) h2
    omega
  by_cases h3 : j<i
  · have h2 := Nat.dvd_sub (by omega : x+j ≤ x+i) a b
    have := Nat.le_of_dvd (by omega : 0<x+i-(x+j)) h2
    omega
  omega

theorem upperPrime {n m k j : Nat} (hn : 0<n) (hm : n+k ≤ m)
    (hj : 1 ≤ j) (hk : j ≤ k) (hp : IsPrime (m+j)) :
    block n k ≠ block m k := by
  intro h
  have he : 1<(m+j)^1 := by simpa using hp.1
  have H := (transfer hp he h).mpr ⟨j,hj,hk,by rw [Nat.pow_one]; exact Nat.dvd_refl _⟩
  obtain ⟨i, _, hi, hd⟩ := H
  rw [Nat.pow_one] at hd
  have := Nat.le_of_dvd (by omega : 0<n+i) hd
  omega

theorem coprimePow {x y : Nat} (h : Nat.gcd x y = 1) (e : Nat) :
    Nat.gcd x (y^e) = 1 := by
  induction e with
  | zero => simp
  | succ e ih =>
    rw [Nat.pow_succ]
    have H := Nat.gcd_mul_dvd_mul_gcd x (y^e) y
    rw [h, ih, Nat.one_mul] at H
    exact Nat.dvd_antisymm H (Nat.one_dvd _)

theorem gcdExtraction {x y A B : Nat} (hx : 0<x) (e : Nat)
    (h : y^e*A = x^e*B) : (x / (Nat.gcd x y))^e ∣ A := by
  let g := Nat.gcd x y
  have gx : g ∣ x := Nat.gcd_dvd_left _ _
  have gy : g ∣ y := Nat.gcd_dvd_right _ _
  have hg : 0<g := Nat.gcd_pos_of_pos_left _ hx
  have hh : Nat.gcd (x/g) (y/g) = 1 := by
    rw [Nat.gcd_div gx gy]; exact Nat.div_self hg
  have eq : (y/g)^e*A = (x/g)^e*B := by
    apply Nat.eq_of_mul_eq_mul_left (Nat.pow_pos hg)
    rw [←Nat.mul_assoc, ←Nat.mul_assoc, ←Nat.mul_pow, ←Nat.mul_pow,
        Nat.mul_div_cancel' gy, Nat.mul_div_cancel' gx]
    exact h
  have hcop : Nat.gcd ((x/g)^e) ((y/g)^e)=1 := by
    rw [Nat.gcd_comm]
    apply coprimePow
    rw [Nat.gcd_comm]
    exact coprimePow hh e
  have hd : (x/g)^e ∣ (y/g)^e*A := ⟨B,eq⟩
  have H := Nat.gcd_mul_dvd_mul_gcd ((x/g)^e) ((y/g)^e) A
  rw [hcop, Nat.one_mul, (Nat.gcd_eq_left_iff_dvd).mp hd] at H
  exact Nat.dvd_trans H (Nat.gcd_dvd_right _ _)

-- A concrete, scaled determinant obstruction for the large-length-seven test.
theorem tinyFactor {S u : Int} (h : (S*u).natAbs < S.natAbs) : u = 0 := by
  rw [Int.natAbs_mul] at h
  by_cases H : u.natAbs=0
  · omega
  · have t := Nat.mul_le_mul_left S.natAbs (by omega : 1 ≤ u.natAbs)
    omega

theorem twoForms {S q p a b c d : Int} (hq : q ≠ 0) (det : a*d ≠ c*b)
    (row1 : (S*(a*q-b*p)).natAbs < S.natAbs)
    (row2 : (S*(c*q-d*p)).natAbs < S.natAbs) : False := by
  have h1 : a*q = b*p := by have := tinyFactor row1; omega
  have h2 : c*q = d*p := by have := tinyFactor row2; omega
  have h : (a*d)*q = (c*b)*q := by
    calc (a*d)*q = d*(a*q) := by ac_rfl
         _ = d*(b*p) := by rw [h1]
         _ = b*(d*p) := by ac_rfl
         _ = b*(c*q) := by rw [h2]
         _ = (c*b)*q := by ac_rfl
  have Z : (a*d-c*b)*q = 0 := by rw [Int.sub_mul, h, Int.sub_self]
  have := (Int.mul_eq_zero.mp Z).resolve_right hq
  omega

-- At a reduced horizontal strip, the least positive displacement in the
-- basis (a,u),(b,-v) is one of three prescribed steps.
theorem legalStep {u v w W : Int} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hu' : u ≤ W) (hv' : v ≤ W) (hw : 0 ≤ w) (hw' : w ≤ W) :
    let z := if w+u ≤ W then w+u else if v ≤ w then w-v else w+u-v
    0 ≤ z ∧ z ≤ W := by
  dsimp
  split <;> first | omega | (split <;> omega)

theorem leastStep {a b u v w W i j : Int}
    (ha : 0 < a) (hb : 0 < b) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hw : 0 ≤ w) (hw' : w ≤ W) (hgap : W < u+v)
    (forward : 0 < i*a+j*b)
    (lo : 0 ≤ w+i*u-j*v) (hi : w+i*u-j*v ≤ W) :
    (if w+u ≤ W then a else if v ≤ w then b else a+b) ≤ i*a+j*b := by
  have ha' : 0 ≤ a := by omega
  have hb' : 0 ≤ b := by omega
  have ia : i ≤ 0 → i*a ≤ 0 := by
    intro h
    simpa only [Int.zero_mul] using Int.mul_le_mul_of_nonneg_right h ha'
  have jb : j ≤ 0 → j*b ≤ 0 := by
    intro h
    simpa only [Int.zero_mul] using Int.mul_le_mul_of_nonneg_right h hb'
  have iu : 1 ≤ i → u ≤ i*u := by
    intro h
    simpa only [Int.one_mul] using Int.mul_le_mul_of_nonneg_right h hu
  have jv : 1 ≤ j → v ≤ j*v := by
    intro h
    simpa only [Int.one_mul] using Int.mul_le_mul_of_nonneg_right h hv
  have I : 0 ≤ i := by
    by_cases h : i ≤ -1
    · have h1 := ia (by omega)
      have h2 : 1 ≤ j := by
        by_cases t : j ≤ 0
        · have := jb t; omega
        · omega
      have h3 := jv h2
      have h4 := Int.mul_le_mul_of_nonneg_right h hu
      rw [Int.neg_mul, Int.one_mul] at h4
      omega
    · omega
  have J : 0 ≤ j := by
    by_cases h : j ≤ -1
    · have h1 := jb (by omega)
      have h2 : 1 ≤ i := by
        by_cases t : i ≤ 0
        · have := ia t; omega
        · omega
      have h3 := iu h2
      have h4 := Int.mul_le_mul_of_nonneg_right h hv
      rw [Int.neg_mul, Int.one_mul] at h4
      omega
    · omega
  by_cases e : i=0
  · subst i
    simp only [Int.zero_mul] at *
    have J' : 1 ≤ j := by
      by_cases f : j=0
      · subst j; simp at forward
      · omega
    have := jv J'
    have h := Int.mul_le_mul_of_nonneg_right J' hb'
    rw [Int.one_mul] at h
    split <;> first | omega | (split <;> omega)
  have h := Int.mul_le_mul_of_nonneg_right (by omega : 1 ≤ i) ha'
  rw [Int.one_mul] at h
  by_cases f : j=0
  · subst j
    have := iu (by omega)
    simp only [Int.zero_mul] at *
    split <;> first | omega | (split <;> omega)
  have t := Int.mul_le_mul_of_nonneg_right (by omega : 1 ≤ j) hb'
  rw [Int.one_mul] at t
  split <;> first | omega | (split <;> omega)

-- No factoring library is needed to turn power transfer into divisibility.
def Atom (p : Nat) : Prop :=
  1 < p ∧ ∀ r : Nat, r ∣ p → 1 < r → r = p

theorem atomPrime {p : Nat} (h : Atom p) : IsPrime p := by
  refine ⟨h.1, ?_⟩
  intro a b hab
  by_cases ha : p ∣ a
  · exact Or.inl ha
  right
  have hg : Nat.gcd p a = 1 := by
    have hp := h.1
    have ht := Nat.gcd_pos_of_pos_left a (show 0 < p by omega)
    by_cases hh : 1 < Nat.gcd p a
    · have e := h.2 _ (Nat.gcd_dvd_left p a) hh
      exact False.elim (ha (Nat.gcd_eq_left_iff_dvd.mpr e))
    · omega
  have H := Nat.gcd_mul_dvd_mul_gcd p a b
  rw [hg, Nat.one_mul, Nat.gcd_eq_left_iff_dvd.mp hab] at H
  exact Nat.dvd_trans H (Nat.gcd_dvd_right _ _)

theorem atomDivisor {x : Nat} (hx : 1 < x) :
    ∃ p, Atom p ∧ p ∣ x := by
  induction x using Nat.strongRecOn with
  | ind x ih =>
    by_cases h : ∃ d, d ∣ x ∧ 1 < d ∧ d < x
    · obtain ⟨d, hd, he, hlt⟩ := h
      obtain ⟨p, hp, hpd⟩ := ih d hlt he
      exact ⟨p, hp, Nat.dvd_trans hpd hd⟩
    · refine ⟨x, ⟨hx, ?_⟩, Nat.dvd_refl _⟩
      intro r hr ht
      have := Nat.le_of_dvd (by omega : 0 < x) hr
      by_cases he : r < x
      · exact False.elim (h ⟨r, hr, ht, he⟩)
      · omega

theorem powerTest {x y : Nat} (hx : 0 < x)
    (h : ∀ p e : Nat, IsPrime p → 1 < p^e → p^e ∣ x → p^e ∣ y) :
    x ∣ y := by
  induction x using Nat.strongRecOn generalizing y with
  | ind x ih =>
    by_cases hs : 1 < x
    · obtain ⟨p, hp, hd⟩ := atomDivisor hs
      have hp' := atomPrime hp
      have hp0 := hp.1
      have hy : p ∣ y := by
        have h1 := h p 1 hp' (by rw [Nat.pow_one]; omega) (by rwa [Nat.pow_one])
        rwa [Nat.pow_one] at h1
      obtain ⟨c, hc⟩ := hd
      obtain ⟨d, rfl⟩ := hy
      have hc0 : 0 < c := by
        by_cases hh : c = 0
        · rw [hh, Nat.mul_zero] at hc; omega
        · omega
      have hcx : c < x := by
        have ht := Nat.mul_le_mul_right c (by omega : 2 ≤ p)
        omega
      rw [hc]
      apply Nat.mul_dvd_mul_left
      apply ih c hcx hc0
      intro q e hq he hd
      by_cases qp : q = p
      · subst q
        have t : p^(e+1) ∣ x := by
          rw [hc, Nat.pow_succ, Nat.mul_comm (p^e) p]
          exact Nat.mul_dvd_mul_left p hd
        have lt : 1 < p^(e+1) := by
          rw [Nat.pow_succ]
          have := Nat.mul_le_mul_left (p^e) (by omega : 1 ≤ p)
          rw [Nat.mul_one] at this
          omega
        have h2 := h p (e+1) hp' lt t
        rw [Nat.pow_succ, Nat.mul_comm (p^e) p] at h2
        exact Nat.dvd_of_mul_dvd_mul_left (by omega : 0 < p) h2
      · have hnp : ¬ q ∣ p := fun u => qp (hp.2 q u hq.1)
        exact powerStrip hq hnp e (h q e hq he (hc.symm ▸
          Nat.dvd_trans hd (Nat.dvd_mul_left c p)))
    · have : x = 1 := by omega
      rw [this];exact Nat.one_dvd _

theorem blockPos (x k : Nat) : 0 < block x k := by
  induction k with
  | zero => exact Nat.zero_lt_one
  | succ k ih =>
    rw [block]
    exact Nat.pos_of_ne_zero (Nat.lcm_ne_zero (by omega) (by omega))

theorem gapBlock {m n k : Nat} (hm : n+k ≤ m)
    (h : block n k = block m k) :
    block m k ∣ block (m-n-k) (2*k-1) := by
  apply powerTest (blockPos m k)
  intro p e hp he hd
  obtain ⟨j, hj, hj', hdj⟩ := (powerHit hp e k he).mp hd
  rw [←h] at hd
  obtain ⟨i, hi, hi', hdi⟩ := (powerHit hp e k he).mp hd
  have ht := Nat.dvd_sub (by omega : n+i ≤ m+j) hdj hdi
  have hsub : m+j-(n+i) = m-n-k+(k+j-i) := by omega
  rw [hsub] at ht
  exact Nat.dvd_trans ht (member (by omega : 1 ≤ k+j-i) (by omega))

theorem gapObstruction {m n k : Nat} (hm : n+k ≤ m)
    (h : block (m-n-k) (2*k-1) < block m k) :
    block m k ≠ block n k := by
  intro eq
  exact Nat.not_le_of_lt h (Nat.le_of_dvd (blockPos _ _) (gapBlock hm eq.symm))

theorem baseline {x k : Nat} : block 0 k ∣ block x k := by
  induction k with
  | zero => exact Nat.dvd_refl _
  | succ k ih =>
    have hpos : 0 < k+1 := by omega
    have hl := Nat.mod_lt x hpos
    have he := Nat.mod_add_div x (k+1)
    have hdiv : k+1 ∣ x+(k+1-x%(k+1)) := by
      refine ⟨x/(k+1)+1,?_⟩
      rw [Nat.mul_add, Nat.mul_one]
      omega
    have ht := Nat.dvd_trans hdiv (member (by omega : 1 ≤ k+1-x%(k+1))
      (by omega : k+1-x%(k+1) ≤ k+1))
    rw [block, Nat.zero_add]
    apply Nat.lcm_dvd
    · exact Nat.dvd_trans ih (Nat.dvd_lcm_left _ _)
    · exact ht

-- Common entry of all upper blocks in a run, with K ≤ k ≤ G.
theorem commonCore {n m k l h K G p e t : Nat}
    (hm : n+k ≤ m) (h1 : l ≤ m) (h2 : m ≤ h) (h3 : K ≤ k) (h4 : k ≤ G)
    (ht : h < t) (ht' : t ≤ l+K) (hp : IsPrime p) (he : 1 < p^e)
    (hd : p^e ∣ t) (col : block n k = block m k) :
    ∃ v, n < v ∧ v ≤ n+G ∧ v ≤ h ∧ p^e ∣ v := by
  have hh : p^e ∣ m+(t-m) := by rwa [show m+(t-m) = t by omega]
  obtain ⟨i, hi, hi', hv⟩ := (transfer hp he col).mpr
    ⟨t-m, by omega, by omega, hh⟩
  exact ⟨n+i, by omega, by omega, by omega, hv⟩

-- The anchor is selected ONCE, before the other upper prime is chosen.
theorem anchorWindow {n m k G p j : Nat} (hm : n+k ≤ m) (hG : k ≤ G)
    (hj : 1 ≤ j) (hj' : j ≤ k) (hp : IsPrime p) (hd : p ∣ m+j)
    (col : block n k = block m k) :
    ∃ v, 1 ≤ v ∧ v ≤ m ∧ p ∣ v ∧
        ∀ q t, IsPrime q → 1 ≤ t → t ≤ k → q ∣ m+t →
        ∃ w, 1 ≤ w ∧ w ≤ m ∧ v < w+G ∧ w < v+G ∧ q ∣ w := by
  have e : 1 < p^1 := by simpa using hp.1
  obtain ⟨i, hi, hi', hv⟩ := (transfer hp e col).mpr
    ⟨j, hj, hj', by rwa [Nat.pow_one]⟩
  rw [Nat.pow_one] at hv
  refine ⟨n+i, by omega, by omega, hv, ?_⟩
  intro q t hq ht ht' hqt
  have eq : 1 < q^1 := by simpa using hq.1
  obtain ⟨r, hr, hr', hw⟩ := (transfer hq eq col).mpr
    ⟨t, ht, ht', by rwa [Nat.pow_one]⟩
  rw [Nat.pow_one] at hw
  exact ⟨n+r, by omega, by omega, by omega, by omega, hw⟩

-- Equality at consecutive denominators forces an integer slope.
theorem consecutiveRatio {u v t : Nat} (ht : 0 < t)
    (h : u*(t+1) = v*t) : ∃ r, u = r*t ∧ v = r*(t+1) := by
  rw [Nat.mul_add, Nat.mul_one] at h
  have ht' : t ∣ u*t+u := by rw [h]; exact Nat.dvd_mul_left _ _
  have hu := Nat.dvd_sub (by omega : u*t ≤ u*t+u) ht' (Nat.dvd_mul_left t u)
  rw [Nat.add_sub_cancel_left] at hu
  obtain ⟨r,hr⟩ := hu
  rw [Nat.mul_comm] at hr
  refine ⟨r,hr,?_⟩
  apply Nat.eq_of_mul_eq_mul_right ht
  rw [←h, hr, Nat.mul_add, Nat.mul_one, Nat.add_mul]

theorem forcedAlignment {n m i j h q k : Nat}
    (hl : h*n < m+k) (hr : m < h*n+h*k) (hi : i ≤ k) (hj : j ≤ k)
    (hq : (h+1)*k < q) (hn : q ∣ n+i) (hm : q ∣ m+j) :
    h*(n+i) = m+j := by
  have hd := Nat.dvd_trans hn (Nat.dvd_mul_left (n+i) h)
  rw [Nat.add_mul, Nat.one_mul] at hq
  rw [Nat.mul_add] at hd ⊢
  have := Nat.mul_le_mul_left h hi
  by_cases h1 : h*n+h*i < m+j
  · have t := Nat.dvd_sub (by omega : h*n+h*i ≤ m+j) hm hd
    have := Nat.le_of_dvd (by omega : 0 < m+j-(h*n+h*i)) t
    omega
  by_cases h2 : m+j < h*n+h*i
  · have t := Nat.dvd_sub (by omega : m+j ≤ h*n+h*i) hd hm
    have := Nat.le_of_dvd (by omega : 0 < h*n+h*i-(m+j)) t
    omega
  omega

-- One determinant calculation for small frequencies and for linear forms.
theorem smallDet {x y a b c d : Int}
    (h : (a*x-b*y).natAbs*d.natAbs+(c*x-d*y).natAbs*b.natAbs < x.natAbs) :
    a*d = c*b := by
  have t : x*(a*d-c*b) = (a*x-b*y)*d-(c*x-d*y)*b := by
    rw [Int.mul_sub, Int.sub_mul, Int.sub_mul]
    rw [show b*y*d = d*y*b by ac_rfl, show x*(a*d) = a*x*d by ac_rfl,
        show x*(c*b) = c*x*b by ac_rfl]
    omega
  have h1 := Int.natAbs_sub_le ((a*x-b*y)*d) ((c*x-d*y)*b)
  rw [Int.natAbs_mul (a*x-b*y), Int.natAbs_mul (c*x-d*y), ←t] at h1
  have h2 := tinyFactor (Nat.lt_of_le_of_lt h1 h)
  omega

theorem twoApprox {x y p q a b c d : Int} (hq : q ≠ 0) (hdet : a*d ≠ c*b)
    (h1 : (a*x-b*y).natAbs*q.natAbs+(p*x-q*y).natAbs*b.natAbs < x.natAbs)
    (h2 : (c*x-d*y).natAbs*q.natAbs+(p*x-q*y).natAbs*d.natAbs < x.natAbs) :
    False := by
  have A := smallDet h1
  have B := smallDet h2
  rw [Int.mul_comm p b] at A
  rw [Int.mul_comm p d] at B
  exact twoForms (S := 1) (p := p) hq hdet (by simp [A]) (by simp [B])

-- If p/q ≤ a/b ≤ r/s and qr-ps=1, then b is at least min(q,s).
theorem prefixDenominator {p q r s a b : Int}
    (hb : 0 < b) (hq : b < q) (hs : b < s) (hdet : q*r-p*s=1)
    (hl : p*b ≤ a*q) (hr : a*s ≤ r*b) : False := by
  have eq : q*(r*b-a*s)+s*(a*q-p*b) = b := by
    rw [Int.mul_sub, Int.mul_sub, show q*(a*s) = s*(a*q) by ac_rfl,
      show q*(r*b) = q*r*b by ac_rfl, show s*(p*b) = p*s*b by ac_rfl]
    have := congrArg (fun z : Int => z*b) hdet
    dsimp at this
    rw [Int.sub_mul, Int.one_mul] at this
    omega
  have h0 := Int.mul_nonneg (by omega : 0 ≤ q) (by omega : 0 ≤ r*b-a*s)
  have h1 := Int.mul_nonneg (by omega : 0 ≤ s) (by omega : 0 ≤ a*q-p*b)
  by_cases A : 1 ≤ r*b-a*s
  · have t := Int.mul_le_mul_of_nonneg_left A (by omega : 0 ≤ q)
    rw [Int.mul_one] at t
    omega
  by_cases B : 1 ≤ a*q-p*b
  · have t := Int.mul_le_mul_of_nonneg_left B (by omega : 0 ≤ s)
    rw [Int.mul_one] at t
    omega
  rw [show r*b-a*s=0 by omega, show a*q-p*b=0 by omega,
      Int.mul_zero, Int.mul_zero] at eq
  omega

-- A combined necessary condition, not an assumption that the open cases close.
theorem necessary {m n k : Nat} (hm : n+k ≤ m) (col : block n k = block m k) :
    block 0 k ∣ block m k ∧ block m k ∣ block (m-n-k) (2*k-1) ∧
    ∀ p e, IsPrime p → k < p^e → 1 < p^e → p^e ∣ block m k →
    ∃ i j, 1 ≤ i ∧ i ≤ k ∧ 1 ≤ j ∧ j ≤ k ∧ p^e ∣ n+i ∧ p^e ∣ m+j ∧
        ∀ r s, r ≤ k → s ≤ k → p^e ∣ n+r → p^e ∣ m+s → r = i ∧ s = j := by
  refine ⟨baseline, gapBlock hm col, ?_⟩
  intro p e hp hk he hd
  obtain ⟨j, hj, hj', hdj⟩ := (powerHit hp e k he).mp hd
  rw [←col] at hd
  obtain ⟨i, hi, hi', hdi⟩ := (powerHit hp e k he).mp hd
  exact ⟨i,j,hi,hi',hj,hj',hdi,hdj,fun _ _ hr hs hdr hds =>
    ⟨uniqueHit hk hr hi' hdr hdi, uniqueHit hk hs hj' hds hdj⟩⟩

end EP677

#print axioms EP677.member
#print axioms EP677.powerStrip
#print axioms EP677.powerLcm
#print axioms EP677.powerHit
#print axioms EP677.transfer
#print axioms EP677.uniqueHit
#print axioms EP677.upperPrime
#print axioms EP677.coprimePow
#print axioms EP677.gcdExtraction
#print axioms EP677.tinyFactor
#print axioms EP677.twoForms
#print axioms EP677.legalStep
#print axioms EP677.leastStep
#print axioms EP677.atomPrime
#print axioms EP677.atomDivisor
#print axioms EP677.powerTest
#print axioms EP677.blockPos
#print axioms EP677.gapBlock
#print axioms EP677.gapObstruction
#print axioms EP677.baseline
#print axioms EP677.commonCore
#print axioms EP677.anchorWindow
#print axioms EP677.consecutiveRatio
#print axioms EP677.forcedAlignment
#print axioms EP677.smallDet
#print axioms EP677.twoApprox
#print axioms EP677.prefixDenominator
#print axioms EP677.necessary
