/-!
Formal verification of DNA <-> RNA 2-bit Layer Parity (Ebenen-Parität) in `blindspot-bridge`.

Proves:
1. Bijection between 2-bit words (`Fin 4`) and `RnaBase` (`A, C, G, U`).
2. Layer parity (`transcribe` / `reverseTranscribe` bijection + exact 2-bit code invariance).
3. Watson-Crick RNA reverse-complement involution (`rnaRevComp (rnaRevComp seq) = seq`).
4. Symmetry of RNA folding compatibility (`canPairRna a b = canPairRna b a`, incl. G-U wobble).
-/

namespace RnaParity

inductive DnaBase where
  | A | C | G | T
  deriving DecidableEq, Repr

inductive RnaBase where
  | A | C | G | U
  deriving DecidableEq, Repr

def encodeDna : DnaBase → Fin 4
  | .A => 0
  | .C => 1
  | .G => 2
  | .T => 3

def encodeRna : RnaBase → Fin 4
  | .A => 0
  | .C => 1
  | .G => 2
  | .U => 3

def decodeRna : Fin 4 → RnaBase
  | ⟨0, _⟩ => .A
  | ⟨1, _⟩ => .C
  | ⟨2, _⟩ => .G
  | ⟨3, _⟩ => .U

def transcribe : DnaBase → RnaBase
  | .A => .A
  | .C => .C
  | .G => .G
  | .T => .U

def reverseTranscribe : RnaBase → DnaBase
  | .A => .A
  | .C => .C
  | .G => .G
  | .U => .T

/-- 1. Bijection between RnaBase and Fin 4. -/
theorem decode_encode_rna (r : RnaBase) : decodeRna (encodeRna r) = r := by
  cases r <;> rfl

theorem encode_decode_rna (x : Fin 4) : encodeRna (decodeRna x) = x := by
  rcases x with ⟨v, hv⟩
  match v with
  | 0 => rfl
  | 1 => rfl
  | 2 => rfl
  | 3 => rfl
  | n + 4 => omega

/-- 2. Layer Parity: DNA archive <-> RNA working layer is lossless and bit-invariant. -/
theorem layer_parity_dna (d : DnaBase) : reverseTranscribe (transcribe d) = d := by
  cases d <;> rfl

theorem layer_parity_rna (r : RnaBase) : transcribe (reverseTranscribe r) = r := by
  cases r <;> rfl

theorem bit_layer_invariance (d : DnaBase) : encodeRna (transcribe d) = encodeDna d := by
  cases d <;> rfl

/-- 3. RNA Watson-Crick complement and reverse-complement involution. -/
def rnaWcComp : RnaBase → RnaBase
  | .A => .U
  | .C => .G
  | .G => .C
  | .U => .A

theorem rnaWcComp_involutive (r : RnaBase) : rnaWcComp (rnaWcComp r) = r := by
  cases r <;> rfl

def rnaRevComp (seq : List RnaBase) : List RnaBase :=
  (seq.map rnaWcComp).reverse

theorem rnaRevComp_involutive (seq : List RnaBase) : rnaRevComp (rnaRevComp seq) = seq := by
  simp only [rnaRevComp, List.map_reverse, List.reverse_reverse, List.map_map]
  have h : (rnaWcComp ∘ rnaWcComp) = id := by
    funext r
    exact rnaWcComp_involutive r
  simp [h]

/-- 4. RNA folding compatibility (Watson-Crick + G-U wobble) is symmetric. -/
def canPairRna (a b : RnaBase) : Bool :=
  match a, b with
  | .A, .U | .U, .A => true
  | .C, .G | .G, .C => true
  | .G, .U | .U, .G => true
  | _, _ => false

theorem wobble_symmetric (a b : RnaBase) : canPairRna a b = canPairRna b a := by
  cases a <;> cases b <;> rfl

/-- 5. Explicit Layer Parity Bit e ∈ Fin 2 (0 = DNA archive, 1 = RNA working layer) & Bit-XOR Projections. -/
structure LayerState where
  base : Fin 4
  parity : Fin 2
  deriving DecidableEq, Repr

def toggleParity (e : Fin 2) : Fin 2 :=
  ⟨1 - e.val, by omega⟩

def xorToggleLayer (s : LayerState) : LayerState :=
  { base := s.base, parity := toggleParity s.parity }

def projectDna (s : LayerState) : LayerState :=
  { base := s.base, parity := 0 }

def projectRna (s : LayerState) : LayerState :=
  { base := s.base, parity := 1 }

def xorComplement2 (x : Fin 4) : Fin 4 :=
  ⟨3 - x.val, by omega⟩

theorem toggleParity_involutive (e : Fin 2) : toggleParity (toggleParity e) = e := by
  rcases e with ⟨v, hv⟩
  match v with
  | 0 => rfl
  | 1 => rfl
  | n + 2 => omega

theorem xorToggleLayer_involutive (s : LayerState) :
    xorToggleLayer (xorToggleLayer s) = s := by
  rcases s with ⟨b, e⟩
  simp only [xorToggleLayer]
  congr 1
  exact toggleParity_involutive e

theorem xorToggleLayer_preserves_base (s : LayerState) :
    (xorToggleLayer s).base = s.base := rfl

theorem projectDna_idempotent (s : LayerState) :
    projectDna (projectDna s) = projectDna s := rfl

theorem projectRna_idempotent (s : LayerState) :
    projectRna (projectRna s) = projectRna s := rfl

theorem xorComplement2_involutive (x : Fin 4) :
    xorComplement2 (xorComplement2 x) = x := by
  rcases x with ⟨v, hv⟩
  match v with
  | 0 => rfl
  | 1 => rfl
  | 2 => rfl
  | 3 => rfl
  | n + 4 => omega

/-- 6. 4-State Fibonacci Transition Engine on Fin 4 × Fin 4 (invertible, Pisano period π(4) = 6). -/
structure Fib4State where
  a : Fin 4
  b : Fin 4
  deriving DecidableEq, Repr

def fib4Step (s : Fib4State) : Fib4State :=
  { a := s.b, b := ⟨(s.a.val + s.b.val) % 4, Nat.mod_lt _ (by omega)⟩ }

def fib4Prev (s : Fib4State) : Fib4State :=
  { a := ⟨(s.b.val + 4 - s.a.val) % 4, Nat.mod_lt _ (by omega)⟩, b := s.a }

theorem fib4Step_invertible (s : Fib4State) : fib4Prev (fib4Step s) = s := by
  rcases s with ⟨⟨a, ha⟩, ⟨b, hb⟩⟩
  simp only [fib4Step, fib4Prev]
  have h1 : ((a + b) % 4 + 4 - b) % 4 = a := by omega
  simp [h1]

theorem fib4_pisano_period_6 :
    fib4Step (fib4Step (fib4Step (fib4Step (fib4Step (fib4Step ⟨0, 1⟩))))) = ⟨0, 1⟩ := by
  rfl

end RnaParity
