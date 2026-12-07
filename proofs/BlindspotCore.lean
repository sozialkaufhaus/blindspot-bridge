/-!
Formal verification of the 4-state 2-bit DNA encoding used in `blindspot-bridge`.

Proves:
1. Losslessness (bijection) between `Base` (`A, C, G, T`) and 2-bit words (`Fin 4`: `00, 01, 10, 11`).
2. Bit-complement symmetry (`XOR 0b11` corresponds exactly to Watson-Crick pairing `A <-> T`, `C <-> G`).
3. Involution of reverse-complement (`revComp (revComp seq) = seq` for arbitrary sequences).
-/

namespace BlindspotCore

inductive Base where
  | A | C | G | T
  deriving DecidableEq, Repr

def encodeBase : Base → Fin 4
  | .A => 0  -- 0b00
  | .C => 1  -- 0b01
  | .G => 2  -- 0b10
  | .T => 3  -- 0b11

def decodeBase : Fin 4 → Base
  | ⟨0, _⟩ => .A
  | ⟨1, _⟩ => .C
  | ⟨2, _⟩ => .G
  | ⟨3, _⟩ => .T

def compBase : Base → Base
  | .A => .T
  | .C => .G
  | .G => .C
  | .T => .A

/-- 2-bit bitwise complement (`~x &&& 0b11`, equivalently `3 - x`). -/
def complement2 (x : Fin 4) : Fin 4 :=
  ⟨3 - x.val, by omega⟩

/-- 1. Losslessness: decoding after encoding recovers the exact base. -/
theorem decode_encode (b : Base) : decodeBase (encodeBase b) = b := by
  cases b <;> rfl

/-- 1b. Inverse bijection: encoding after decoding recovers the exact 2-bit value. -/
theorem encode_decode (x : Fin 4) : encodeBase (decodeBase x) = x := by
  rcases x with ⟨v, hv⟩
  match v with
  | 0 => rfl
  | 1 => rfl
  | 2 => rfl
  | 3 => rfl
  | n + 4 => omega

/-- 2. Bit-complement symmetry: 2-bit inversion matches Watson-Crick pairing. -/
theorem bit_complement_symmetry (b : Base) :
    decodeBase (complement2 (encodeBase b)) = compBase b := by
  cases b <;> rfl

/-- 2b. Involution on single bases. -/
theorem compBase_involutive (b : Base) : compBase (compBase b) = b := by
  cases b <;> rfl

def revComp (seq : List Base) : List Base :=
  (seq.map compBase).reverse

/-- 3. Involution on arbitrary DNA sequences: `revComp (revComp seq) = seq`. -/
theorem revComp_involutive (seq : List Base) : revComp (revComp seq) = seq := by
  simp only [revComp, List.map_reverse, List.reverse_reverse, List.map_map]
  have h : (compBase ∘ compBase) = id := by
    funext b
    exact compBase_involutive b
  simp [h]

end BlindspotCore
