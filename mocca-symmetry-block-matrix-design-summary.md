# Symmetry-Block Matrix Type for MOCCa: Design Summary

This document summarizes a design for a dense, block-structured matrix type to be
implemented in the MOCCa repository (github.com/IAA-ULB/MOCCa). It is written so
that an agent (VIBE CLI) or a collaborator can start implementation without the
preceding discussion.

## 0. Implementation status

This document records design intent, agreed conventions, amendments and
measured records - each amendment stays inline in the section it amends,
dated and commit-referenced. It deliberately carries no running progress
narrative: live step status (one row per landed step, commit hashes and
executed gates) is in `SPRINT.md`, open user decisions in `DECISIONS.md`,
and out-of-scope findings in the personal cross-sprint notes registry
(see SPRINT.md's header note) - the tracked ones at the repo root.

## 1. Purpose and scope

MOCCa calculations are done in a basis of single-particle wavefunctions (spwfs)
that are symmetry-adapted and stored in a fixed order. Operators acting on this
basis respect three discrete symmetries, so an operator matrix decomposes into a
small number of dense blocks. The goal is a derived type that:

- stores only the nonzero blocks dictated by selection rules,
- keeps all block data contiguous and BLAS-friendly,
- hands the stored blocks to consumers that contract them with
  densities, amplitudes and other operator matrices at dense-BLAS speed,
- supports Hermitian and anti-Hermitian operators,
- has zero quantum-number logic at runtime (all resolved at construction).

Mat-vec and mat-mat operations were part of the original goal and are
dropped by the consumer audit of 2026-11-19 (section 6).

Constraints agreed with Wouter:

- Basis states are ordered; a simple integer array `HFblocks(0:7)` gives the
  number of states in each symmetry sector, in storage order.
- Isospin is limited to `T_z = ±1/2` (proton / neutron).
- Blocks are dense; matrices are constructed explicitly, in full.
- Total matrix sizes are typically around 1000 x 1000; single-node performance
  matters most. MPI distribution is out of scope for now.
- STy conservation can be assumed in all cases.

## 2. Symmetry model

The three symmetries that induced block structure in all matrices 
are parity (P), z-signature (Rz), and isospin (T_z). Each acts on 
the basis as a Z2 grading:

- parity: even / odd
- z-signature: +1 / -1
- isospin: proton / neutron

Encode a symmetry sector as a 3-bit integer `s = 0..7`. Bit assignment
agreed with Wouter (2026-11-16), chosen so that a sector word coincides
with MOCCa's symmetry-block index minus one:

- bit 0: z-signature (Rz): 0 = q(Rz) = +i, 1 = q(Rz) = -i. Rz is linear
  and antihermitian, so its eigenvalues are +/- i; the bit carries their
  sign (time reversal flips it).
- bit 1: parity (0 = even, 1 = odd)
- bit 2: isospin (0 = neutron, 1 = proton)

An operator carries a symmetry word `op` (3 bits) with the same encoding:
bit 0 = whether the operator flips the Rz q-value sign, bit 1 = the parity
of the operator (odd operators carry 1), bit 2 = isoscalar
(bit clear, preserves proton/neutron) vs isovector-flipping in T_z (bit set).

Selection rule: an operator with symmetry word `op` couples sector `s` to
exactly one sector:

```
s' = IEOR(s, op)
```

Because XOR is an involution, each sector has exactly one partner and an
operator matrix has at most 8 nonzero blocks (fewer when sectors are empty).
This is the only place selection rules appear; everything downstream sees a
flat list of at most 8 dense blocks.

### 2a. The y-time-simplex characteristic (agreed 2026-11-17)

The y-time-simplex is STy = P x T x Ry, parity times time-reversal times
y-signature: a hermitian, antilinear involution, STy**2 = +1. The spwfs
MOCCa stores are its invariants,

  STy \psi = \psi^*(x,-y,z,sigma) = \psi .

For an operator O of definite characteristic STy O STy^-1 = sigma x O,
sigma = +/- 1, the matrix elements over the stored basis therefore obey

  < i | O | j > = < STy \psi_i | O | STy \psi_j > = sigma x < i | O | j >* ,

so STY_EVEN operators (sigma = +1) have purely real and STY_ODD operators
(sigma = -1) purely imaginary matrix elements. For even (odd) operators the
one-body matrix elements are the REAL (IMAGINARY) part of the spinor inner
product of the spwfs.

STy introduces NO block structure: every stored state is an invariant, so
there is no grading to pair, no XOR bit, and the pairing machinery of section
2 is untouched. The characteristic is a phase constraint on the stored
numbers and joins Hermiticity on the structure side of the type:

- Classifiability (agreed 2026-11-18): every operator handled by the type is
  classifiable - Hermitian or anti-Hermitian, and STy-even or STy-odd. Both
  classes are MANDATORY `init` inputs, `herm` (HERMITIAN / ANTIHERMITIAN)
  and `sty` (STY_EVEN / STY_ODD); there is no STY_NONE and no general,
  non-(anti-)Hermitian kind input.
- The storage kind is DERIVED from the classes as

      kind = herm x sty

  i.e. the stored numbers - the real part (STY_EVEN) or the imaginary part
  (STY_ODD) of the matrix elements - form a symmetric matrix for a
  Hermitian STY_EVEN or an anti-Hermitian STY_ODD operator, and an
  antisymmetric one for a Hermitian STY_ODD or an anti-Hermitian STY_EVEN
  operator. Hermiticity makes the real part symmetric and the imaginary
  part antisymmetric; an anti-Hermitian operator flips both.
- Completeness: in a build that conserves the time simplex (goodqn bit 3,
  the case for every SYMSTRING in the tree) the omitted half of the
  complex matrix elements is identically zero and the single stored matrix
  IS the complete operator. With bit 3 clear the same inputs still define
  a consistent single matrix - the selected half of the (re, im) pair
  model of section 12, the other half a separate matrix - but no
  completeness claim. The mask is stored verbatim by init and read by
  consumers as the completeness criterion; init does not gate on it.
- Producers: fill callbacks compute the real or the imaginary part of the
  spinor product according to the characteristic; the callback interface
  is frozen (section 5), so the producer hands the same value to its
  callback through `params`.
- Consumers (audited 2026-11-19): every consumer in the tree contracts
  the matrices with other matrices or reads them elementwise - traces
  against densities (moments, CompCOMCorrection), elementwise products
  of two operator matrices (the `Ksum_Mij` ATDHFB sums), elementwise
  contractions with the FAM amplitude matrices (`X = -(F + dH)`, the
  strength sums), and within-block matmuls against consumer-owned
  Bogoliubov/canonical transformations. No consumer applies an operator
  to a basis vector, so the planned mat-vec combination of packed
  two-column complex vectors is dropped (section 6).
- Caveat for composed objects: the classifiability assumption covers
  physical one-body operators. It does NOT cover products of two
  non-commuting classifiable operators (AB of Hermitian A and B is
  neither Hermitian nor anti-Hermitian: AB = {A,B}/2 + [A,B]/2) - one
  more reason the mat-mat product is out of scope entirely (dropped
  2026-11-19, section 6): no consumer forms operator products, and
  one-body Q^2 through sp matrices is impossible in any MOCCa basis
  (the truncated basis does not resolve Q|i>).
- Character table, electric multipoles (agreed 2026-11-17): r^l Re Y_lm is
  STY_EVEN and r^l Im Y_lm is STY_ODD for every m - the characteristic is
  m-independent, unlike the symmetry word, which flips the signature bit
  for odd m. J_y is STY_ODD. Character tables are producer-side knowledge;
  for operators acting on spin they depend on MOCCa's spin convention for
  STy and must be taken from the existing symmetry machinery, not
  re-derived.

Two convention safeguards. The design presumes the +1 invariance above: a
basis holding STy \psi = -psi states would need per-state signs theta_i
theta_j in the reality constraint, which MOCCa's conventions do not
produce. And a single-particle state cannot simultaneously be an Rz
eigenstate and a sigma_z = Rz.T invariant - MOCCa stores Rz eigenstates,
so no second, z-simplex-based reality constraint exists and STy is the one
antiunitary characteristic the type carries.

AMENDED 2026-12-07 (D-1 resolution, commit 08780ae2): the (herm, sty)
machinery above is the LINEAR-operator classification. The type gained the
`lin` component (LINEAR / ANTILINEAR), and the kind rule branches on it:
kind = herm*sty for LINEAR objects, kind = herm for ANTILINEAR ones, whose
herm carries the adjoint class in the ANTILINEAR sense (the (O.T)† =
−(T²)(O.T) convention; with fermionic T every composite of a hermitian
linear operator is antilinear-hermitian, a theorem needing no component or
family input). The sty input keeps its role for both species: routing the
stored half, carried over from the honest operator. Section 3 records the
type change; sections 14.1 and 15.2 the per-family tables.


### 2b. Bijection with MOCCa's HFBlocks bookkeeping (confirmed)

Confirmed against the sources: wavefunctions.f90 (block bookkeeping header,
`iniwavefunctions`), gennilsson.f90 and nil8.f90 (all Nilsson seeds have
q(Rz) = +i; `kparz` is the parity), transform.f90 (block pairing/merging when
reading more symmetric solutions) and src_heph/heph_symmetries.py
(`multiply_quantum_numbers`: per-isospin block slots 1,2 carry the positive
parity-q, slots 3,4 the negative; even slots carry q = -i).

MOCCa's `HFBlocks(B)` counts the spwfs of sector `s = B - 1`:

| MOCCa block B | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| sector s = B-1 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| isospin | n | n | n | n | p | p | p | p |
| parity | + | + | - | - | + | + | - | - |
| q(Rz) | +i | -i | +i | -i | +i | -i | +i | -i |

Occupation patterns of the basis sectors:

- EV8 symmetries ('Rz,T,P,STy'): blocks 1, 3, 5, 7 -> sectors 0, 2, 4, 6.
- Time-reversal broken: blocks 2, 4, 6, 8 additionally populated ->
  sectors 1, 3, 5, 7.
- Parity broken ('Rz,T,STy' / 'Rz,STy'): the eight-slot grid PERMITS
  blocks 1, 2, 5, 6 (sectors 0, 1, 4, 5), but at runtime only blocks
  1, 5 are populated: the parity blocks MERGE into them, every stored
  state is q(Rz) = +i (user-confirmed 2026-11-19), and blocks 2, 6
  carry zero count for as long as T is conserved; blocks 3, 4, 7, 8
  remain empty throughout the run and the parity bit of a basis sector
  is vacuous. The s = block - 1 encoding is thereby untouched in every
  build.

Convention note for antiunitary operations: if any of the three symmetry
operations is antiunitary (involves complex conjugation) in the convention
used, the imaginary part of a complex operator carries that bit complemented
(see section 8). The type supports this by letting the real and imaginary
parts carry independent symmetry words; it must be decided once, in the
constructor, based on MOCCa's existing symmetry conventions for q-values.

### 2c. Good quantum numbers of the stored basis (agreed 2026-11-17)

The operator word of section 2 describes the *physical* character of an
operator. The XOR pairing additionally presumes that the sector words
describe definite quantum numbers of the stored basis. The two coincide for
all three bits when the corresponding self-consistent symmetry is conserved,
but a build may break one: then the states of both characters are merged into
a single storage block and the corresponding quantum number is not *good*.
The classic case is parity (section 2): parity-broken builds store
everything in blocks 1, 2, 5, 6, and the parity bit of a basis sector is
vacuous.

Call the discrete good quantum numbers that actually label the basis of a
given build its good quantum numbers, encoded as a 4-bit mask: bits 0-2
with the same bit assignment as the sector words, bit 3 for the
y-time-simplex characteristic of section 2a:

```
bit 0 : q(Rz) good    - set iff this build conserves Rz
bit 1 : parity good  - set iff this build conserves P
bit 2 : Tz good      - always set for nucleonic bases
bit 3 : STy good     - set iff this build conserves the y-time-simplex,
                       whose invariants the stored spwfs then are
```

Bits 0-2 and bit 3 play different roles, applied exactly once,
inside `init` (section 4):

```
effective word = AND(physical word, goodqn)  ! bits of quantum numbers that
                                             ! are not good act diagonally
s' = IEOR(s, effective word)

goodqn itself is stored verbatim; bit 3 is NOT a pairing bit - it is the
completeness criterion for the STy characteristic (section 2a), read by
consumers to know whether a tagged matrix is the entire operator
```

The physical classes `herm` and `sty` are mandatory init inputs and are
never masked: a classifiable operator keeps its classes in every build.
Bit 3 only determines whether the stored half is the complete (anti-)
Hermitian operator (bit set) or one half of the complex pair model
(section 12).

- odd-l operator in a parity-broken build: the mask clears the parity bit,
  the blocks are diagonal - exactly what the by-hand `$PBROKEN` guards
  achieve in the current `Qlm_spme`.
- odd-m operator: the signature bit is kept, and populated sectors pair with
  their signature partners - nonzero when both signatures are stored
  (TR-broken builds: the wobbling-relevant operators), and exactly zero when
  only q(Rz) = +i is stored (TR-conserving builds). No special case.
- parity-conserving build whose single-particle space happens to contain no
  odd-parity states: the odd-parity sectors are empty, so an odd-l operator
  yields the (correct) zero matrix through the empty-sector skip.

The mask is a fact of the build scenario and cannot be recovered from the
runtime block counts: `[a,b,0,0,p,q,0,0]` arises both in a parity-broken
build - where an odd-l operator is nonzero within blocks 1, 2, 5, 6 - and in
a parity-conserving, TR-broken build whose basis simply lacks odd-parity
states, where the same operator gives exactly zero. In MOCCa the mask is a
`geninfo` constant injected by Hephaestos at generation time (`$GOODQN`,
computed from the build's symmetry generators by the same identity check the
`$PCONSERVED` substitution uses - bit 0 iff the Rz generator is present, bit
1 iff the P generator is, bit 3 iff the STy generator is, which avoids e.g.
the 'P' inside a 'PT' generator when parsing SYMSTRING tokens), and handed
to the constructor by every caller. These four bits are the only
build-dependent information on this path: the routine of step 3 (section 13)
contains no `$`-marker logic at all. Bit 3 does not mask the pairing (a
conserved time simplex neither merges nor separates blocks) and is not a
gate; it is the consumer's completeness criterion for the characteristic
of section 2a, and every SYMSTRING in the tree today declares
STy, so it is set in all existing configs.

AMENDED 2026-11-20 (DECISIONS.md D-7, second round): the mask grows a
fifth bit - bit 4 (16), "T good", set iff the build's symmetry
generators include time reversal itself (the SYMSTRING token 'T'),
computed by the same generator identity check as bit 3: NLO-style
builds set it, NLO-T-style clear it. Like bit 3 it never masks the
pairing; it is the SCENARIO BIT of the section-15.8 T-doubling layer.
Bit 4 set: the stored basis is the +i half of a T-symmetric set, the
complete doubled-basis matrix, the fold packaging and the
doubled-basis trace contract are defined. Bit 4 clear: the doubling
layer degenerates - the basis is the whole physical basis, word-1
operators store both signatures explicitly, the physical trace is the
plain numerical trace - while the section-2a classes stay meaningful
in every build (STy is conserved even in NLO-T, 'Rz,P,STy'). Marker-free
code (the 15.8 contracts, the unit arms) thus reads from the object
what the `$TR`/`$NTR` marker tells marked call sites. The bit is a
config fact, not a runtime observation, and is safe against both error
directions: a T-conserving build can never populate the -i blocks
(2, 4, 6, 8), and a T-broken basis transiently holding only
q(Rz) = +i Nilsson seeds - exactly the case a block-count heuristic
would misreport as T-conserved - carries the bit legitimately clear.
The unit-test default mask stays 15 (doubling off unless a caller
passes it); production call sites already hand the injected `$GOODQN`
verbatim. First generation under this rule (15.9 row 1, 2026-11-20):
NLO 31, NLO-P 29, NLO-T 15, NLO-TP 13 - the T-broken pair carries the
bit legitimately clear, the parity-broken build conserves T and sets
it.

### 2d. TR-folded composites (agreed 2026-11-19, design stage)

In a build that stores only the q(Rz) = +i sectors - every
parity-conserving config, blocks 1, 3, 5, 7 - the stored basis is one
half of the doubled single-particle basis, and the omitted -i partners
are the time reverses of the stored states (MOCCa's T is fermionic,
T**2 = -1, section 14). A `$TR`-marked consumer that needs the
cross-signature content of a signature-flipping operator can then not
read it off the honest operator matrix - the partner sectors are empty
and the honest matrix is structurally zero (the odd-m multipole
precedent). What it needs is the composite

    < i , O T , j >  =  < psi_i | O | T psi_j >  ,

the honest matrix element of O between a stored row state and the
time-reversal image of a stored column state: a piece of the honest
operator matrix over the doubled basis, folded back onto the stored half
- the matrix elements "of nabla with the time reverses of the states", in
the words of the agreement. Rather than handling this case per family,
every generator family exposes the folded twin through ONE uniform
convention:

- Construction: the honest kernel with the time-reversed image of the
  ket, exactly as the wavefunctions.f90 machinery already implements it
  - the `t` kernels for the angmom family, the TR flag of
  `Transfer_psi`/`Transfer_derpsi` for the gradient family. Producers
  wrap the existing kernels verbatim, values per stored pair, as
  everywhere in this sprint; no re-derivation of the fold conventions.
- Word: T conserves parity and isospin and flips the Rz grading, so the
  twin's physical word is `IEOR(word, 1)` - observed in both existing
  families (J_x word 1 -> word 0; \nabla_x word 3 -> word 2).
- Herm: the composite is HERMITIAN as an operator for the angmom family
  (measured 2026-11-19, section 14.1): with MOCCa's FERMIONIC time
  reversal, T**2 = -1, the user-accepted chain
  ` (J.T)^dagger = -T**2 (J.T) = +(J.T)` holds. The blanket ANTIHERMITIAN
  rule asserted earlier is REFUTED by the oracle: both folded angmom
  twins measure SYMMETRIC storage (kind +1). CAVEAT: the section-2a
  kind = herm * sty machinery does not transfer to antilinear composites
  - the sty-odd twin (K_y) needs herm = ANTIHERMITIAN as the
  kind-completing LABEL (herm = kind * sty), not as a physical class.
  Classes of future families (nabla section 15, spin, ...) remain
  per-family assertions, each settled by its own kernel-transpose oracle:
  kind signs are test assertions, never assumptions.
- Sty: carried over from the honest operator, per component. Kind is
  settled by measurement, not derived (the caveat above): the angmom
  twins measure kind +1 BOTH (symmetric storage, section 14.1); the
  \nabla twins of section 15.2 are pending their own oracle.
- Existence and marker policy: the twins EXIST in every build and the
  generator modules stay marker-free; their callers gate - only `$TR`
  -marked call sites construct them, dead code in TR-broken builds by
  construction, not by preprocessing.

The convention absorbs its own special cases. The twin of an honest
operator whose word has bit 0 clear (J_z word 0, \nabla_z word 2) has
bit 0 set: in a `$TR` build its partner sectors are empty and it is
structurally zero through the ordinary empty-sector skip - "needs
no folded twin" is a corollary, not a rule. In a `$TR` build exactly one
of {honest, twin} carries content per family, decided by bit 0 of the
honest word; in a `$NTR` build the honest objects carry everything and
no twin is ever constructed.

Every TR-conserving config stores the +i half only, parity-broken
included (user-corrected 2026-11-19): when parity breaks, the parity
blocks MERGE - the basis never gains -i states while T is conserved -
so the collapse above covers NLO-P just like NLO. The +i-only reading
of the composite - "the honest matrix elements with the time reverses
of the stored states" - is what every `$TR` call site consumes, and the
doubled basis materialising T-images alongside the stored states is the
reference shape for the oracle proposed in 15.6. A bookkeeping caution
(user-confirmed 2026-11-19): 2b's occupation row lists the grid-PERMITTED
slots - under merged parity only blocks 1 and 5 are populated at
runtime and every stored state is q(Rz) = +i, so the constructor's
`s = block - 1` encoding stands in every build.

Consumers address objects by name (honest vs folded), never through
build-dependent array slots - dissolving the fill-slot semantic overload
that CompNablaMelements' array carries today (section 15.1).

Scope: a PRODUCER-SIDE convention. The type changes not at all - a
folded composite is an ordinary classifiable matrix over the stored
basis (one stored half, its classes, its masked word), which is why
block_matrix_module must not learn about time reversal; T-knowledge
stays with the kernels of the generator modules. Families covered so
far: the angular-momentum generators of section 14 (K_x, K_y) and the
gradient generators of section 15 (\nabla_x.T, \nabla_y.T). Multipoles
are deliberately NOT folded: section 13.5 remains the gate for their
odd-m / imaginary-operator content end to end.

AMENDED 2026-11-20 (DECISIONS.md D-7): the placement rule above is
relaxed, deliberately, at the METADATA level only - the type DOES
change, by two producer-supplied descriptive components (section 3):
`tau`, the operator's time parity, and `folded`, the honest-vs-composite
identity. What the rule protected stays protected: no TimeReverse kernels
or fold documentation in the type, no fill logic reads either component
inside block_matrix_module, the `$TR` call-site gate stays with the
callers, and every sign remains an oracle-arbitrated assertion. The
point of the metadata is the opposite of machinery: the TR role of an
object becomes readable FROM the object (today it survives only in the
generator entry-point names and, for the sty-odd composites, in the D-1
`herm` overload - which stays a separate labelling decision), and the
deductions consumers used to re-argue per family (trace over the
doubled basis, mirror factors, structural zeros) become centrally
implemented contracts (section 15.8), asserted once by the unit arms.

AMENDED 2026-12-07 (D-1 resolution, commit 08780ae2): the CAVEAT above is
resolved representationally - the sty-odd composite's ANTIHERMITIAN
kind-completing label is retired. The composites init with the lin =
ANTILINEAR species and herm = HERMITIAN, the antilinear adjoint class;
kind = herm follows without the sty factor (section 3 amendment, the
14.1/15.2 tables updated).

## 3. Type definitions

Per-block storage is a rank-2 allocatable, not an offset into one flat buffer.
With at most 8 blocks this costs nothing, keeps each block contiguous with a
natural leading dimension, and makes population callbacks trivial (direct
rank-2 view of the destination).

```fortran
type :: sym_block
  integer :: srow, scol      ! sector indices 0..7 (bookkeeping for construction)
  integer :: is, js          ! 1-based global start of the row/column sectors
  real(8), allocatable :: A(:, :)   ! (m, n), contiguous, LDA = m
end type

integer, parameter :: HERMITIAN           =  1   ! physical class under O†
integer, parameter :: ANTIHERMITIAN     = -1   ! physical class under O†
integer, parameter :: STY_EVEN           =  1   ! <i|O|j> purely real (§2a)
integer, parameter :: STY_ODD            = -1  ! <i|O|j> purely imaginary (§2a)
integer, parameter :: KIND_SYMMETRIC    =  1    ! A(s',s) =   A(s,s')^T
integer, parameter :: KIND_ANTISYMMETRIC = -1   ! A(s',s) = - A(s,s')^T

type :: block_matrix
  integer :: symmetry       ! operator symmetry word, 0..7 (physical, §2b)
  integer :: goodqn         ! good-quantum-number mask of the basis (§2c);
                            ! 0..31, bits 0-2 = sector gradings, bit 3 = STy
                            ! good (§2a), bit 4 = T good (§2c, D-7 of
                            ! 2026-11-20 - the 15.8 doubling-layer scenario);
                            ! 15 = every grading/characteristic good,
                            ! doubling layer off (the standalone default)
  integer :: kind            ! storage kind DERIVED in init: kind = herm*sty
                            ! for LINEAR objects (§2a), kind = herm for
                            ! ANTILINEAR ones (D-1 resolution, 2026-12-07):
                            ! KIND_SYMMETRIC or KIND_ANTISYMMETRIC, never zero
  integer :: sty            ! y-time-simplex characteristic (§2a), the input
                            ! class verbatim: STY_EVEN / STY_ODD. No block
                            ! structure: tells producers and consumers which
                            ! part of the complex matrix elements the stored
                            ! real numbers are (real part / imaginary part).
                            ! herm is recoverable as kind * sty for LINEAR
                            ! objects only
  integer :: tau            ! operator time parity: T O T^-1 = tau*O
                            ! (physical; composites inherit per 15.8).
                            ! D-7 metadata (2026-11-20): producer-supplied,
                            ! per-family asserted and oracle-arbitrated;
                            ! descriptive - no fill logic reads it here
  logical :: folded         ! .true. = the TR-folded composite <a|O T|b>
                            ! (2d), not the honest operator. D-7 metadata
                            ! (2026-11-20): descriptive identity only,
                            ! stored verbatim, like goodqn's bit 3
  integer :: lin            ! LINEAR / ANTILINEAR: the operator species;
                            ! selects the kind rule (D-1 resolution,
                            ! 2026-12-07). ANTILINEAR requires folded;
                            ! init refuses otherwise. rotate accepts
                            ! ANTILINEAR objects (bilinear U^T A U law)
  integer :: n               ! total basis size, sum(HFblocks)
  integer :: nblocks         ! number of stored blocks, <= 8
  type(sym_block) :: blocks(8)
  integer :: st(0:8)         ! first 1-based global index of each sector,
                             ! st(8) = n+1 (section 3a, scheme 2)
contains
  procedure :: init, sector_of, fill_blocks, dense, print_dense
end type
```

(`add_element`, shown in earlier drafts of this snippet, was dropped, and
with it (2026-11-20, DECISIONS.md D-6) the whole element-wise path: the
call audit found no caller of `fill_elements`/`element_filler` or the
`new_block_matrix` sugar outside the block-matrix unit net, and every real
producer populates whole blocks. partner access is `dense()`'s kind
algebra alone. KIND_GENERAL existed in earlier drafts and was dropped with the
classifiability agreement of section 2a: the kind is derived from the two
mandatory physical classes and can never be zero.)

AMENDED 2026-11-20 (D-7): the two metadata components above join the
verbatim inputs. `tau` (named constants TAU_EVEN / TAU_ODD = +1 / -1, the
2a HERMITIAN/STY_EVEN pattern): every operator the type handles has
definite time parity - composites inherit the parent's,
T(OT)T^-1 = tau(O)(OT) (15.8) - so it is a MANDATORY init input mirroring
the 2a class inputs, and every producer call site (both generator
families, the test arms) passes it at migration. `folded`: a plain
logical, honest = .false., composites = .true.; it names the section-2d
identity explicitly so the D-1 herm overload stops being the only trace
of foldedness - the D-1 labelling decision itself stays separate.
fewer. Neither component derives anything in init: both are stored verbatim,
like goodqn's bit 3, and both are inputs of the 15.8 contracts.

AMENDED 2026-11-20 (user decision, the rename commit): the component
`folded` is renamed `TR_composite` (type field, init dummy, metadata
keywords at every init call site). Rationale: in MOCCa "folded" is
mesh-folding vocabulary (the folding module, fold planes), while the
attribute names the time-reversal composite <a|O T|b> - the rename
disambiguates and states the operator identity. The design text keeps
"folded composite/twin" as the concept vocabulary; only the COMPONENT
name changed. The type-listing snippet above retains the historical name
as the record of the landing.

AMENDED 2026-12-07 (D-1 resolution by implementation, commit 08780ae2):
the type gains the `lin` component (LINEAR / ANTILINEAR = +1 / -1, the
2a constant pattern), an OPTIONAL init input defaulting to LINEAR so
every honest call site is unchanged. For ANTILINEAR objects `herm` is
the adjoint class in the antilinear sense - HERMITIAN for every TR
composite of a hermitian linear operator, by the fermionic-T theorem -
and kind = herm: the sty-odd composites' kind-completing ANTIHERMITIAN
label (the D-1 overload) is retired. Guards: init refuses an
unrecognised lin and refuses ANTILINEAR without TR_composite = .true.
Unit net: test_antilinear (the kind rule over the four (herm, sty)
combinations) and refusal scenarios 10-12. The kind signs stay
oracle-arbitrated; the theorem
replaces only the LABEL, never a measurement.

AMENDED 2026-12-08 (the step-22 defect, first CI-red of the sprint):
rotate ACCEPTS ANTILINEAR objects. Their entries form a bilinear (not
sesquilinear) form, which the real sector-diagonal rotations of 6a
transform exactly as U^T A U - the same per-block arithmetic rotate
applies to a linear map, so the 6a partner-relation proof carries over
unchanged (it uses only the kind formula, and kind = herm for the
composites). The consumer exists: calcJ2andBelyaev_HFB's cantransfo
legs rotate the TR-folded J composites of the scenario-blind block
packaging. The 2026-12-07 refusal ("no consumer exists") had it
backwards - the consumer it precluded was the very migration 6a's
amendment describes, and landing that migration against the honest
generators instead of the composites zeroed the jx/jy content of every
TR-conserving HFB run (0/0 NaN in the rotational correction, CI
failures of blocking/fission/symmetries/continuation). test_antilinear
now also judges the bilinear law against independent dense products;
the rotate-refusal scenario is retired (the refusal net renumbers to
its current 12).

The (anti-)Hermitian operator relates partner blocks of the stored real
numbers by `A(s',s) = kind * A(s,s')^T` with `kind = ±1`. A block
whose sector is its own partner (`s' = s`, which happens per bit where the
operator word is 0) is square and internally symmetric or antisymmetric; store
it dense anyway and use the symmetry only as a consistency check (at 1000 x
1000 scale dense BLAS beats triangle packing).

### 3a. Indexing conventions (Fortran is 1-based; sector words stay 0-based)

Fortran array bounds are a choice. Distinguish three roles:

- Sector words (0..7) are bit patterns, not array indices. Keep them
  0-based so `IEOR(s, op)` applies directly and `s > sp` is meaningful.
  Declare the arrays they index with lower bound 0: `HFblocks(0:7)`,
  `off(0:8)` (or `st(0:8)`), so no `±1` adjustments leak into logic.
  A 1-based sector encoding would require `IEOR(s-1, op) + 1` at every use.
- Global-basis offsets interact with 1-based Fortran vectors. Two coherent
  schemes; pick one and use it everywhere:
  1. 0-based offsets: `off(0) = 0`, slices written `x(j0+1 : j0+n)`.
     Uniform with the sector convention; one `+1` per slice.
  2. 1-based bounds array (recommended): `st(0:8)` with `st(s)` the first
     global index of sector `s` and `st(8) = n+1`, slices
     `x(st(s) : st(s+1)-1)`. The `+1` appears once, in the cumulative sum.

Scheme 2 is adopted (2026-11-16): the matrix component is named `st` and
each block carries the 1-based starts `is`, `js` of its row/column sectors.
- The MOCCa boundary is the only place 1-based input appears: existing
  arrays such as the current `HFblocks` are 1-based with their own block
  ordering. Convert once in the constructor, which also fixes the
  bijection between MOCCa's block ordering and the 3-bit sector word.

## 4. Construction from HFblocks

```fortran
subroutine init(this, HFBlocks, symmetry, herm, sty, goodqn)
  ! HFBlocks(1:8): the GLOBAL MOCCa count array (HFBlocks_global),
  ! in MOCCa block ordering; sector s = block s+1 (section 2a).
  ! herm:          mandatory physical class: HERMITIAN or ANTIHERMITIAN.
  ! sty:           mandatory y-time-simplex characteristic (section 2a):
  !                STY_EVEN (stored numbers = real part of the matrix
  !                elements) or STY_ODD (= imaginary part).
  ! goodqn:        optional good-quantum-number mask of the basis
  !                (section 2c); 0..31, bits 0-2 = sector gradings,
  !                bit 3 = STy good (section 2a), bit 4 = T good
  !                (section 2c amendment, 2026-11-20 - arms the 15.8
  !                doubling layer), default 15; stored
  !                verbatim - bits 0-2 enter the pairing word, bit 3 is
  !                the consumers' completeness criterion for sty.
  ! 0. kind = herm * sty  <- the derived storage kind; stored in
  !    this%kind together with the verbatim characteristic in this%sty.
  ! 1. counts(s) = HFBlocks(s+1)   <- the only 1-based-to-0-based step.
  !    st(0) = 1; st(s+1) = st(s) + counts(s).
  ! 2. word = AND(symmetry, goodqn)  <- the only place the grading bits of
  !    the mask are applied; bits of quantum numbers that are not good act
  !    diagonally.
  !    For s = 0..7: sp = IEOR(s, word).
  !    Skip if counts(s) == 0 or counts(sp) == 0.
  !    If s > sp: skip (partner access covers it; the derived kind is
  !    always +/- 1).
  !    Otherwise append a block with srow=sp, scol=s, is=st(sp), js=st(s),
  !    allocate A(counts(sp), counts(s)) = 0.
end subroutine
```

Properties after init:

- At most 8 blocks; exactly one stored block per surviving sector pair.
- Blocks come in sector pairs and only one per pair is stored; the partner
  is reconstructed at access time by the derived sign and transposition
  (dense()).
- For a totally symmetric operator (`symmetry = 0`), all blocks are diagonal
  in sector space (square, internally symmetric/antisymmetric).
- A purely real operator can simply leave the imaginary part absent (see
  section 8) without special cases.
- `symmetry` stores the physical word as handed in; the pairing word derived
  in init is `AND(symmetry, goodqn)` on the grading bits (section 2c). With
  the default `goodqn = 15` the pairing reduces to the pure XOR of section 2.
- `kind` stores the DERIVED storage kind `herm * sty` of section 2a and is
  always +/- 1; `sty` stores the characteristic verbatim. The block list is
  independent of both. Producers fill the real (STY_EVEN) or imaginary
  (STY_ODD) part of the spinor product accordingly; consumers read the
  components to interpret the stored numbers and to combine packed complex
  vectors.

Index-to-sector mapping for element-wise construction is an 8-entry scan:

```fortran
pure integer function sector_of(this, i)
  ! 1 <= i <= n; returns -1 for indices outside the basis
  do s = 7, 0, -1
    if (i >= this%st(s)) return s
end function
```

## 5. Populating the blocks

The clean association mechanism is a callback through a dummy procedure with
an abstract interface; do not store procedure pointers as components.

```fortran
abstract interface
  subroutine block_filler(srow, scol, A, params)
    integer, intent(in) :: srow, scol   ! sectors 0..7 of row/column
    real(8), intent(out) :: A(:, :)     ! block to overwrite entirely
    class(*), intent(in) :: params      ! optional state (fields, couplings, ...)
  end subroutine
end interface

subroutine fill_blocks(this, fill, params)
  ! For each stored block b:
  !   call fill(blocks(b)%srow, blocks(b)%scol, blocks(b)%A, params)
  ! OpenMP parallel over blocks is safe: distinct destinations.
end subroutine
```

Guarantees and rules:

- The filler is called only for stored blocks. Hermitian/anti-Hermitian
  partner consistency is the type's responsibility, not the filler's; the
  type either maintains partners itself or handles them at access time.
- The filler receives `srow`/`scol` so it can apply the correct symmetry
  phase factors (this is where MOCCa's signature/isospin phase conventions
  for matrix elements enter).
- `params` carries state (fields, densities, coupling constants). Keep the
  signature fixed; extend `params`, not the interface.
- Amendment (2026-11-20, DECISIONS.md D-6): the per-element fallback
  (`element_filler` through `fill_elements`) and the `new_block_matrix`
  constructor sugar are DROPPED - the call audit found no caller outside
  the block-matrix unit net; every producer fills whole blocks through
  `block_filler`, so population is the single path above. `add_element`,
  addressing global (i, j), had already been considered and rejected:
  routing non-stored partner elements would either double-count or
  offload partner logic to callers, and partner consistency is anyway
  resolved at access time, never by writing.

## 6. Runtime operations

All runtime code loops over `blocks(1:nblocks)` only. No quantum numbers,
no XOR, no selection-rule checks.

Amendment (agreed 2026-11-19): the mat-vec and mat-mat steps of the
original design are DROPPED. A consumer audit over the tree found no
place where MOCCa applies a one-body operator matrix to a basis vector:

- moments, CompCOMCorrection, the moments unit net: traces Tr(rho Q)
  against the density, elementwise;
- fission_MOI `Ksum_Mij_*`: elementwise products Qa(i,j) Qb(i,j) summed
  over particle-hole pairs - the ATDHFB sums contract two operator
  matrices, they are never matrix products;
- FAM: `X = -(F + dH)` elementwise on the n x n amplitude matrices,
  strength sums `S = sum conjg(F(i,j)) X(i,j)` elementwise, Bogoliubov
  qp<->sp transforms as within-block matmuls against consumer-owned U/V
  blocks, the free response diagonal in the sp/qp energies, elementwise;
- momentsofinertia: within-block canonical/HF transforms plus
  Belyaev-type trace sums.

Root cause: MOCCa acts with fields on wavefunctions on the mesh through
the density route, never in HF coefficient space. Single-particle ME
matrices exist only to be contracted with other matrices or read
elementwise; `y = A x` over global basis vectors has no caller. Products
of operators have no caller either, and a product of two non-commuting
classifiable operators is itself not classifiable (section 2a), so
mat-mat would not even fit the type.

What remains of the runtime surface:

- `dense()` / `print_dense`: the partner-reconstructing full n x n
  expansion - the consumer shape behind `Qlm_spme_fm`. It is the only
  place partner blocks are synthesised at access time, applying the
  derived kind sign.
- partner-consistency CHECKS: a unit-test operation, not a runtime path -
  verify stored blocks obey `A(s',s) = kind * A(s,s')^T`.
- traces and elementwise contractions stay at the call sites, as today.

AMENDED 2026-12-09 (CompCOMCorrection migration): the type gains
`contract(wrow, wcol, isplit) result(s(2))` - the weighted Frobenius
sum over the REPRESENTED matrix (stored blocks plus the kind partners,
matching dense()'s semantics), split by global row group at `isplit`.
This is the block-native shape of the diagonal-weighted sums the
consumers above perform; CompCOMCorrection's ph and $TR pp legs are its
first users. The $NTR pp leg stays dense: it is a mirrored double-block
sum through conjugp, a different contract, parked as registry item 077.

The transposed-partner access machinery that mat-vec would have needed
is not built; nothing else requires it. The `sym_block%transposed`
component drafted for it was removed with the element-wise path
(2026-11-20, DECISIONS.md D-6) - it was never set and every reader
ignored it; `dense()` reconstructs partners through the kind relation.

### 6a. Basis rotations (agreed 2026-11-19)

The type gains exactly one runtime operation beside `dense()`: the change
of basis of a stored operator by a REAL ORTHOGONAL transformation that is
sector-diagonal - one square orthonormal block U_s per populated sector s.
This is the shape MOCCa's rotation producers actually build: `Canonical`
(HFB.f90) diagonalises rho per MOCCa block (`do B=1,8`) and fills
`cantransfo` exactly block-diagonal sector-wise; the merged
signature-pair loops of `basis_transform`'s `transform_mat` are
conservative about this but mix nothing. In the classifiable,
STy-invariant setting (section 2a) the general unitary group collapses
to this orthogonal sector-diagonal shape: no other unitary preserves
the type's invariants. Out of scope, deliberately (agreed 2026-11-19):

- complex unitaries: a complex combination of STy-invariant spwfs is not
  an STy invariant (STy is antilinear), so the sty classes - and with
  them the whole stored-half model - would lose their meaning; there is
  no caller today.
- rotations mixing sector partners, e.g. the q(Rz) = +i/-i pairs: the
  rotated basis has no definite signature, so no block_matrix can represent
  an operator over it unless the signature bit stops being a good
  quantum number (the goodqn-mask machinery of section 2c would cover
  that case if ever needed); no config in the tree breaks Rz and no
  producer makes such rotations.

Why this does not reopen the dropped mat-mat (section 6): operator
products AB remain out - the product of two non-commuting classifiable
operators is not classifiable. A similarity transform is a different
animal: it is the SAME operator expressed in a rotated basis, and for a
real sector-diagonal orthogonal C the transformation preserves
everything the type stores:

- the rotated basis states are real linear combinations of STy
  invariants, hence STy invariants themselves: the sty classes of all
  operators keep their meaning, and the stored numbers remain the
  selected (real/imaginary) half of the complex matrix elements;
- every stored block transforms independently,
      A'(s', s) = U_{s'}^T A(s', s) U_s  ,
  and the partner relation survives:
      A'(s, s') = U_s^T A(s, s') U_{s'}
                = U_s^T (kind * A(s', s)^T) U_{s'}
                = kind * (U_{s'}^T A(s', s) U_s)^T
                = kind * A'(s', s)^T  .
  herm, sty, kind, the symmetry word, goodqn, the block list and the
  st bounds are ALL unchanged: rotate touches numbers, never metadata.
  Two dense products per stored block (intrinsic matmul: the module
  stays free of explicit BLAS calls, so the standalone unit suite links
  no library); the unstored partner blocks are never
  touched, exactly as everywhere else in section 6.

Type and interface:

```fortran
! One square orthonormal block per sector; empty sectors stay unallocated.
type :: sector_rotation
  real(8), allocatable :: U(:, :)
end type

type :: sym_rotation
  integer :: n                    ! total basis size, sum(HFBlocks)
  integer :: st(0:8)              ! 1-based sector bounds, scheme 2 (3a)
  type(sector_rotation) :: U(0:7) ! populated sectors only
contains
  procedure :: init              ! (HFBlocks): identity per populated sector
  procedure :: init_from_dense   ! (HFBlocks, C, tol): extract the per-sector
                                 !  blocks from a full n x n rotation array
                                 !  (basis_transform convention); refuse a C
                                 !  with nonvanishing off-sector submatrices
                                 !  or non-orthonormal blocks
  procedure :: set_sector        ! hand one sector's block directly (tests);
                                 !  orthonormality checked on the same tol
end type
```

and one addition to block_matrix's `contains` list:

```fortran
procedure :: rotate  ! in place: A_b <- U_{srow}^T A_b U_{scol} for every
                     !  stored block; refuses a rotation whose n and st do
                     !  not match the operand's exactly (same HFBlocks)
```

Conventions:

- C convention of `basis_transform`: each COLUMN of C is a new basis
  vector expressed in the old basis (`psi' = C^T psi`), and the matrix
  of the same operator in the rotated basis is `C^T A C`. `rotate`
  implements exactly this, per block. Consumer-side direction flips
  exist in the tree (e.g. functional.f90 applies `C P C^T` to some of its
  matrices - the inverse direction): callers wanting that hand `rotate`
  the sector-wise transpose of their C. The inverse rotation is always
  the sector-wise transpose (U_s orthogonal: U_s^T = U_s^{-1}); no
  separate interface is built.
- Composition: rotating by R1 and then by R2 is a single rotation by
  the sector-wise composite U_s = U1_s . U2_s; no compose helper is
  built - callers matmul the per-sector blocks, or simply rotate twice.
- goodqn plays no role: rotate acts on storage sectors, never on quantum
  numbers, and inherits every piece of metadata from the operand.

Checks (loud, the module's print-and-stop style), all inside the module:

- `init_from_dense`: every off-sector submatrix of C must vanish within
  the tolerance (proposed default 1e-12 absolute, a named argument;
  MOCCa's producers write exact zeros there today) and every extracted
  block must be orthonormal within it. A C that mixes sectors is
  REFUSED: the rotated matrix would not be representable, and accepting
  it would silently corrupt physics.
- `set_sector`: orthonormality of the handed block, same tolerance.
- `rotate`: the rotation's n and st must match the operand's exactly.

Consumers, now and later (agreed 2026-11-19: this is an infrastructure
step - no consumer migrates with it; the block_matrix unit net is the
net). The production candidates, in the natural order: the `U^T O U`
factor of the FAM qp-space operator in `get_qpme_op` (the full
Bogoliubov image `U^T O U - V^T O^T V +/- ...` is NOT a rotation - the
V terms carry transposes - and stays consumer-side unless its output is
ever made a block_matrix over a qp bookkeeping), the canonical-basis
operator chains of the momentsofinertia / Ksum families, and the
whole-matrix `transform_mat` call sites once their callers migrate.

AMENDED 2026-12-07 (first consumer migration, commits 08780ae2, 50a6181e): the
`sym_rotation` type gains the PAIR constructor `init_pair(HFBlocks, s, C,
[tol])`: the identity rotation with the Kramers pair (s, IEOR(s,1))
extracted from the full n x n array C, the pair's coupling sub-block
checked vanishing (a mixed pair refused; the pair-restricted subset of
init_from_dense's checks - sectors outside the pair are not looked at).
The per-pair shape is DELIBERATE, user-directed: the Bogoliubov
transformations of the qp space mix a Kramers pair and will need the
generalized, pair-mixing successor of this constructor - the
sector-diagonal pair entry is its seed, and the consumer code keeps the
pair structure so that successor lands locally. First consumer:
`calcJ2andBelyaev_HFB`'s first cantransfo legs (jx/jy/jz -> the
canonical-basis j*_can) rotate the scenario-blind Jmu_spme_matrix
packagings per pair and serve the J2 contraction from the rotated
dense expansions. CORRECTED 2026-12-08: the 2026-12-07 landing rotated
the HONEST generators, which are structurally zero over the stored
half while T is conserved - the legs must rotate the packaging
Jmu_spme serves (the honest trio while T is broken, the TR-folded
composites while conserved, D-8), which is what the block entry point
now delivers; the corrected legs are A/B-clean against the
pre-migration binary. The cutoff round trip (HFtransfo) and the jx_can_cut legs stay dense
matmuls: migrating them needs a dense-to-block_matrix packer whose init
inputs (tau, TR_composite) are producer knowledge the D-8
scenario-blind consumer cannot supply - deferred to the qp/Bogoliubov
phase together with the pair-mixing constructor.
DIRECTION (2026-12-07, user): the dense-rotation intermediates are
temporary. The end state is native producers - Canonical (HFB.f90) and
the sphamil diagonalisation fill a sym_rotation by set_sector per
MOCCa block during the diagonalisation itself, so sector-diagonality
holds by construction and the dense cantransfo/HFtransfo arrays (and
with them init_pair's post-hoc extraction) disappear. The dense
currency at the CONSUMER side is not temporary: design 6 keeps
contractions and elementwise reads at the call sites.

AMENDED 2026-12-08 (the deferred legs landed, user direction "Ksum &
momentsofinertia"): the packer problem is solved producer-side, the
D-8 way - `J_canonical_cut(jx_cut, jy_cut, jz_cut, cutw, dress,
transfo, cantransfo)` in angular_momentum rebuilds the scenario-blind
trio, carries it through the HF-diagonal frame for the cutoff dressing
(per-Kramers-pair init_pair rotations there and back; skipped when
the stored basis is the HF basis), dresses the stored blocks with the
caller's one-body weights `cutw(i)` - a symmetric dressing, so the
partner reconstruction of the dense expansion carries it exactly -
and rotates per pair into the canonical basis. The consumer
(calcJ2andBelyaev_HFB) keeps only its cutoff physics: the rotcut
weights through the `j_cutoff_weight` callback and the rotcorr_cut
switch; the dense jx_can_cut matmuls, the HFtransfo round trip and
the pristine stored-basis dense intermediates for that chain retire
(the J20/J11 qp images keep their own stored-basis expansions, taken
before any rotation mutates the objects). The Ksum family audit found
NO rotation-shaped chains on this side: its basis transforms are the
calc_Q20 Bogoliubov images (V terms with transposes), qp-phase
material by the note above - the Ksum share of the 6a candidate list
is hereby discharged as not-applicable.

CORRECTED 2026-12-08 (the cranking A/B, before any commit): the
service's first shape returned ONLY the canonical matrices - but the
legacy legs dressed the dense jx/jy/jz IN PLACE, and the J20/J11
qp images (the printed Belyaev!) consume those DRESSED stored-basis
matrices afterwards. The undressed service left the Belyaev without
its cutoff suppression: a uniform +0.8% at the iteration-0 print.
The service also hands back the dressed stored-basis expansions
(jx/jy/jz) alongside the canonical ones; the consumer's own pristine
dense fills retire entirely.

## 7. Performance notes

- Link against an optimized real BLAS (OpenBLAS/MKL); the kernel calls
  are the dense products inside the fill callbacks and at consumer call
  sites (`dgemm`, and `dgemv` only where a consumer owns a genuine vector).
- Each block is a separate contiguous rank-2 array: good locality, natural
  LDA, no stride games.
- Parallelize fill over the (at most 8) blocks.
- At the intended scale (total n around 1000, blocks around 100-500 per
  side) per-block dense storage is the right tradeoff. Triangle packing
  inside blocks is deliberately not done.

## 8. Testing and validation

- Selection rules: for every operator word 0..7, verify the block list
  matches the XOR pairing of sectors surviving in `HFblocks`.
- Symmetry checks: for KIND_SYMMETRIC/ANTISYMMETRIC, verify stored blocks
  obey `A(s',s) = kind * A(s,s')^T` (unit-level check; the runtime
  partner access path is not built, section 6).
- Mat-vec/mat-mat checks are dropped with the operations (section 6).
- Basis rotations (section 6a): identity is an exact no-op; the round trip
  (rotate by R, then by the sector-wise transposed rotation) recovers the
  blocks at the reassociation level of two dense products per block; the dense reference
  `C^T dense(A) C` agrees with the rotated blocks at their global
  positions; the partner relation `A'(s', s) = kind * A'(s, s')^T` holds
  for the rotated matrix of BOTH kinds (a KIND_ANTISYMMETRIC operand
  stays antisymmetric); the diagonal blocks' per-sector traces are
  invariant under rotation; both sty classes are exercised; the refusal
  paths (non-orthonormal U, off-sector-nonzero C, HFBlocks-mismatched
  rotate) stop loudly.
- Imaginary half of `Qlm_spme_matrix`: the full-box reconstruction oracle
  (section 13.1, validation) - selected off-diagonal elements recomputed
  by direct mesh quadrature of the chamber-extended spinors, judged
  against physics: purely imaginary oracle values for the STY_ODD
  operator, `<j|O|i> = <i|O|j>*` with the stored antisymmetry.
- Benchmarks: profile the fill callbacks' dense products; check OpenMP
  scaling over blocks.

## 9. MOCCa integration notes

- Never edit generated solver code. The type belongs in `src_orig/` (solver
  source), and any build-system or preprocessing adjustments in
  `Hephaestos.py` / `src_heph/` / `configs/`. The module should be plain
  Fortran 2003+ with no preprocessor dependencies so it can be included
  wherever needed.
- Quantum-number conventions (bit assignments for parity, signature,
  isospin; phase factors under signature; the antiunitary mask of section 8)
  must be taken from MOCCa's existing symmetry machinery for q-values, not
  re-invented. The sector bits and the XOR pairing are internal to the
  module; only the constructor converts MOCCa conventions to sector words.
- The natural consumers are the linear-response (FAM) machinery, where
  response matrices and external fields with various symmetry words appear,
  and any place where dense operator matrices on the single-particle basis
  are built explicitly.
- Module name: `block_matrix_module` in `src_orig/block_matrix_module.f90`,
  following MOCCa naming style; `HFblocks` is the existing concept aligned
  with in the constructor. The file must be listed in `no_process_files`
  in `src_heph/preprocess.py` (and in `FORTRANFILES` in `Hephaestos.py` for
  the dry-run report) so Hephaestos copies it verbatim into the build tree;
  an unlisted file is silently skipped by the Makefile-per-file invocation.
  Amendment (2026-11-20, name-unification commit): the type
  `sym_matrix` and its `*_sym_matrix` procedures are renamed to
  `block_matrix` / `*_block_matrix` throughout - one name for the
  concept; `sym_matrix` read as "symmetric matrix" was a standing
  misreading hazard. The block component type stays `sym_block`.

## 10. Suggested implementation order

Live status of the steps below, with commit hashes and executed gates:
the step table in `SPRINT.md` (repo root) - not this section.

1. Core module: sector encoding, `sym_block`, `block_matrix`, `init` from
   `HFblocks`, block-list construction with XOR pairing and kind-based
   partner skipping.
2. `fill_blocks` with the abstract interface, plus the element-wise
   fallback.
3. Generalised multipole matrix elements (detailed plan in section 13):
   the first production consumer. Move the `Qlm_spme`-based machinery from
   `fission_MOI.f90` to `moments.f90` and rebuild it on `block_matrix` for
   all (l, m, Re/Im) electric multipoles in natural units `fm^l`, using the
   good-quantum-number mask of section 2b. The legacy routine stays in
   place as the testing oracle. Also lands the mask in `init`/`geninfo`
   and the dense-expansion helper in the module.
4. (amended 2026-11-19, replaces mat-vec) full-box reconstruction oracle
   for the imaginary half of `Qlm_spme_matrix`: selected off-diagonal
   elements recomputed by direct mesh quadrature of the chamber-extended
   spinors, as a development hook in `moments_testing` beside the moments
   unit net. Together with the partner-consistency checks this closes the
   validation gap the mat-vec step had been assigned.
5. FAM-side migration: `get_qpme_op` off the legacy b-units `Qlm_spme`
   (design step 9); regressions against the parked `fam.NLO.reference.exe`.
   Landed 2026-11-19 (commit 20fca2e5): both call sites ('multipole' l>0
   and 'zcom') feed from `Qlm_spme_fm` in fm^l. A/B against the parked
   anchor on a shared O18/SLy4/HFB state: Q20 and Q22 strength
   famfiles bit-identical, GMRES residuals identical; fam unit tests
   (SLy4) green; fam builds of NLO/NLO-T/NLO-P compile. The zcom call
   site has no working runtime gate - every parity-odd FAM response
   NaNs identically in the parked pre-refactor anchor (l=1 multipole,
   including the committed fam_spurious_mode_subtraction scenario;
   operator_type 'zcom') - so it is source-validated (moments full-box
   oracle covers `Qlm_spme_fm(1,0)` on all builds) with prefactors
   preserved verbatim. The imaginary half stays deferred (section 13.5).
6. (dropped 2026-11-19) mat-mat: no consumer, and products of two
   non-commuting classifiable operators are not classifiable (section 2a).
   The remaining small operations (add, scale, trace) land if and when a
   consumer needs them.
7. (agreed 2026-11-19, intermediate infrastructure step - precedes the
   deferred section 13.5 items) basis rotations: the `sym_rotation` type
   and the `rotate` method of block_matrix (section 6a), plus the
   extension of the block_matrix unit net (section 8). No consumer
   migrates with this step; the first production caller is decided
   later (candidates listed in section 6a).
   Landed 2026-11-19: `sector_rotation`/`sym_rotation` (identity `init`,
   `init_from_dense` with the structure checks, `set_sector`), the
   in-place `rotate`, the orthonormality helper; the unit net extended
   to 53562 checks, plus the 8-scenario refusal program
   `block_matrix_refusal_tests.f90` - the structure guards stop the
   process, so the script drives them per exit status. Gates: unit net
   green (0 failures); golden minimal NLO 4849/4849 numbers
   bit-identical; the moments suite green on NLO / NLO-T / NLO-P
   including the cross-build comparison; mf builds of all four configs
   compile with the frozen make.inc.

## 12. Design decisions to keep

- At most 8 blocks; runtime code never touches quantum numbers.
- Selection rules are one XOR, resolved entirely in `init`.
- Per-block rank-2 allocatables, not one flat buffer.
- Population via dummy-procedure callback with abstract interface; no
   procedure-pointer components.
- Dense blocks, no triangle packing; single node only for now.
- MOCCa boundary: `init` takes the global `HFBlocks_global(1:8)` directly;
  sector word = MOCCa block index - 1 (section 2a). One constructor, one
  place where the bijection appears.
- Offset scheme 2 throughout: 1-based bounds `st(0:8)` with `st(8) = n+1`,
  block starts `is`, `js`; no 0-based global offsets anywhere.
- Operator words handed to `init` are physical (section 2); the
  good-quantum-number mask of section 2c is applied once, inside the
  constructor. MOCCa's mask lives in `geninfo`, derived from the build's
  `SYMSTRING`; producers and consumers of these matrices carry no
  `$`-marker logic.
- Every operator is classifiable (section 2a): `init` takes the mandatory
  physical classes `herm` (HERMITIAN / ANTIHERMITIAN) and `sty`
  (STY_EVEN / STY_ODD) and DERIVES the storage kind as kind = herm * sty.
  No general kind input exists. STy is the one antiunitary constraint in
  play (an Rz eigenstate cannot be a sigma_z = Rz.T invariant, and MOCCa
  stores Rz eigenstates); it carries no block structure - the classes
  select the stored half of the complex matrix elements, never a block.
- goodqn bit 3 (STy good) is not applied by the constructor: the mask is
  stored verbatim and read by consumers as the completeness criterion -
  with the bit set, an STy-tagged matrix is the entire (anti-)Hermitian
  operator; with the bit clear, it is one half of the (re, im) pair below
  and both halves must be built.
- Complex operators are represented as one stored real half plus the
  characteristic telling which part it is; in STy-conserving builds (all
  current configs) that half is the entire operator. The (re, im) pair
  model is retained for any future build that does not declare the time
  simplex: both halves are then separate classifiable-classes-verbatim
  matrices, sharing the symmetry word.
- No mat-vec and no mat-mat in the type (dropped 2026-11-19): no consumer
  applies an operator to a basis vector - MOCCa acts with fields on the
  mesh through the density route - and operator products are both
  consumer-less and unclassifiable. Partner machinery exists only as
  `dense()` and the consistency checks.
- Basis rotations (section 6a) are real orthogonal and sector-diagonal
  only; one bound method `rotate`, in place, metadata-free, touching the
  stored blocks alone. The structure checks (off-sector vanishing of the
  dense source array, orthonormality of every handed block, exact n/st
  match at rotation time) are constructor/rotate-time, loud. Operator
  products remain out of the type.
- TR-folded composites (section 2d) are a producer-side convention, not
  type machinery: the twin kernel is the honest kernel with T's image of
  the ket, its physical word is `IEOR(word, 1)`, it is ANTIHERMITIAN
  (asserted from MOCCa's fold conventions per family, the
  kernel-transpose oracle as arbiter), sty carries over per component,
  and only `$TR`-marked call sites construct it. The type never learns
  about time reversal; folded composites are ordinary classifiable
  matrices over the stored basis.

## 13. Step 3 detailed: generalised multipole matrix elements

Target (agreed 2026-11-17): move the single-particle matrix elements of the
electric multipole operators from `fission_MOI.f90` into `moments.f90`,
rebuild them on `block_matrix`, generalise to all multipoles in natural
units, and keep the old routine in place as a testing oracle. Consumers
found in the tree: `fission_MOI` (collective inertia tensor), `functional`
(`verify_COM_motion`, Q_10 - a pushing-model diagnostic identified at
migration time as DEAD CODE, no call site anywhere; the earlier
"CompCOMCorrection" label was wrong, that routine never used `Qlm_spme`),
`fam` (`get_qpme_op`: multipole fields, z_com), `fam_testing`
([R, P] unit tests, uncalled). All migrated to the block_matrix generator
by 2026-11-19 (step 5 plus the cleanup commit after it); the only
remaining `Qlm_spme` reference is the off-by-default oracle hook in
`fission_MOI`.

### 13.1 Semantics of the new generator

Operator: multiplication by `r^l Re Y_lm` or `r^l Im Y_lm`, evaluated on
the COM-shifted mesh (`meshx_shifted/...`, exactly as the current
`Qlm_spme`), in natural units `fm^l` (the `b^{l/2}` rescaling is dropped).
Loud input checks (`l <= MaxMoment`, `0 <= m <= l`);
symmetry-forbidden combinations return zero matrices silently - guarding
user input against forbidden moments is the business of Hephaestos' moment
list at the input layer (e.g. `read_inertia`), not of this routine.

Output: the stored half of the ME matrix in the HF basis, per the
operator's STy class, as one `block_matrix`:

```fortran
! Im = .false.: r^l Re Y_lm, Hermitian, STY_EVEN - stored numbers are
!   Re <i|Q_lm|j>, init derives kind = KIND_SYMMETRIC
! Im = .true. : r^l Im Y_lm, Hermitian, STY_ODD - stored numbers are
!   Im <i|Q_lm|j>, init derives kind = KIND_ANTISYMMETRIC; in fm^l
subroutine Qlm_spme_matrix(l, m, Im, me_half)
! Dense legacy shape of the stored half, real(nwt,nwt), in fm^l
function Qlm_spme_fm(l, m, Imaginary) result(me)
```

- both operator halves are Hermitian and differ in their STy class:
  `init(HFBlocks_global, op, HERMITIAN, STY_EVEN/STY_ODD, goodqn = ...)`
  per the character table of section 2a (agreed 2026-11-19): STY_EVEN for
  r^l Re Y_lm, STY_ODD for r^l Im Y_lm, for every m. This supersedes the
  step-3 revert note of 2026-11-17: the within-block imaginary matrix
  elements are not artifacts - the STY_ODD class makes the imaginary part
  the physical content of the operator, and with MOCCa's linear
  antihermitian Rz the only antiunitary constraint on the stored basis is
  STy itself, which constrains the matrix elements to be purely imaginary
  but does not annul them.
- physical symmetry word (section 2): `op = mod(m,2) + 2*mod(l,2)` - bit 0
  flips q(Rz) for odd m, bit 1 is the parity of the operator, bit 2 is
  always clear (electric multipoles are isoscalar). Both operator halves
  (Re/Im Y_lm) carry the same word: MOCCa's Rz and P are linear, no
  antiunitary complement (section 8) arises for electric multipoles.
- chamber weighting on the reduced mesh (agreed 2026-11-19, the fill
  callback `Qlm_spme_fill_block` consumes the weights from its `params`):
  the stored mesh covers 2^NUMSYM chambers with `dv` carrying the
  multiplicity; the spwf components extend across the fold planes with
  the per-component reflection signs `sx/sy/sz` of `wavefunctions.f90`
  (the convention the derivative machinery uses), and the operator mesh
  function is of definite reflection character `O(-axis) = oc(axis) O`
  with `oc = +/- 1` estimated numerically from the mesh values. Every
  stored-point component-pair product of a row and a column state
  carries the exact 0-or-1 weight
  `w(k,k') = prod_(folded axis) (1 + s(k,i) s(k',j) oc) / 2`,
  which depends on nothing but the sector pair, the component pair and
  the operator: `Qlm_spme_build_weights` checks the sector-wise
  uniformity of the `sx/sy/sz` signs once, precomputes the entire table
  into the fill state `Qlm_spme_params` once per matrix, and the fill
  callback never touches a reflection character.
  For every block pair allowed by the XOR pairing all weights are 1 and
  the fill reduces to the plain dense products of the legacy routine -
  bit-identical numbers on the real half, so the oracle comparison
  against `Qlm_spme` survives unchanged; a weight 0 zeroes a component
  pair whose chamber contributions cancel through the reflection
  characters, the per-amplitude selection that the sector word cannot
  express.
- all matrix elements are direct mesh integrals of the stored basis
  functions - no time-reversal/signature-partner shortcuts, hence no
  partner-phase conventions to get wrong. Block fill: one dense product
  per spinor-component term per block (real half: `A = sum_k X_k^T
  (Q dv) X_k`; imaginary half: crossed products per spin,
  `A = sum_s [Re_s^T (Q dv) Im_s - Im_s^T (Q dv) Re_s]`), with `dv`
  folded into the weight mesh.
- helper in `block_matrix_module`: the partner-reconstructing dense
  expansion of a `block_matrix` (refactored out of the `print_dense`
  core). It is the return shape behind `Qlm_spme_fm` and the reference
  shape for the elementwise oracle checks of the amended step 4
  (section 10).
- validation status: the real half is oracle-checked against the legacy
  `Qlm_spme` (agreement ~1e-15 relative on all requested moments, also
  with the weighted fill active). The imaginary half is covered by the
  full-box reconstruction oracle (amended step 4): selected off-diagonal
  elements recomputed by extending the spinors across the fold planes
  with the `sx/sy/sz` per-component reflection signs (the folding
  convention of the derivative machinery) and integrating
  `r^l Im Y_lm`, evaluated fresh at the full-box coordinates with the
  same COM shift, with plain cell volumes. The oracle shares only the
  trusted raw inputs with production - the chamber-weight table and the
  numeric `oc` character estimation are bypassed, so the weighting
  machinery itself is under test. Element selection: the
  largest-magnitude element plus a few random off-diagonal ones per
  stored block, in both orderings (i,j) and (j,i). Physics checks:
  purely imaginary oracle values for the STY_ODD operator,
  `<j|O|i> = <i|O|j>*`, and agreement with the stored blocks to ~1e-12
  relative (scalar summation vs the block dgemm products reorders the
  sum). Even-m imaginary halves carry within-sector antisymmetric
  content in every build, so NLO already exercises the type; NLO-T
  populates the odd-m signature-partner blocks additionally and NLO-P
  the parity-masked diagonal case. In the parity-broken build only the
  folded axes are reconstructed (the z-axis is stored unfolded).
  Landed status (2026-11-19): all three builds green - identity at
  reassociation level (max 5.3e-13 / 1.8e-13 / 6.8e-14 absolute on
  NLO / NLO-T / NLO-P), the opposite halves vanish to <= 6.1e-16 in
  every build and every (l, m, half), and the odd-m signature-partner
  imaginary blocks of the TR-broken build agree to ~1e-14.

### 13.2 The old routine stays, as oracle

The current `Qlm_spme` moves `verbatim` from `fission_MOI.f90` to
`moments.f90` (a pure move; behaviour preserved bit-for-bit) and remains
until the amended step 4 (the full-box oracle) validates the imaginary
half AND the FAM consumer `get_qpme_op` has migrated (step 5 / design
step 9) - the deletion gate was redefined 2026-11-19 with the dropping
of the mat-vec step. Amendment 2026-11-19, after step 5 landed: two
further legacy consumers were found in the tree and block deletion -
`functional.f90`'s `verify_COM_motion` (Q10; dead code, no call site
anywhere) and `fam_testing.f90`'s test_RP_commutator (uncalled test
code). Both were migrated in the cleanup commit after step 5, so the
gate is now purely a decision: either `Qlm_spme` and the `fission_MOI`
spme oracle go together (the oracle is its only remaining reference and
uses it as its reference matrix), or both stay. The self-checks in the moments unit net cover the
generator either way. It is the oracle for the agreements below; the
conversion identity is `old [b^{l/2}] = new [fm^l] * 100^(-l/2)`.

### 13.3 Sequencing (one commit per row)

| # | Commit | Contents | Regression net |
|---|---|---|---|
| 0 | park FAM anchor | build `exec/fam.NLO.reference.exe` from the un-refactored tree and park it | none needed |
| 1 | goodqn mask | optional `goodqn` in `init` (+ module header), `$GOODQN` injected by Hephaestos into `geninfo`, masked-init unit tests | `block_matrix_unit_tests`; compile NLO, NLO-T, NLO-P, NLO-TP |
| 2 | pure move | `Qlm_spme` verbatim to `moments.f90` (which gains explicit `use wavefunctions`), deprecation banner | `fission.sh`, `minimal.sh` golden: outputs bit-identical |
| 3 | generator | dense-expansion helper (with its unit tests), `Qlm_spme_matrix` (both operator halves as of 2026-11-19: real `STY_EVEN`/imaginary `STY_ODD`, chamber-weighted fill - formerly the reverted `me_im` of 2026-11-17), `Qlm_spme_fm`, and an off-by-default oracle hook in `fission_MOI`: compute both paths for every requested moment, print the max deviation, run symmetry self-checks. The imaginary half ships unvalidated (no reference path covers it yet) | unit tests; oracle runs NLO / NLO-T / NLO-P (real halves); all four configs compile |
| 4 | inertia switch | `calc_collective_inertia` takes `Qsp` from `Qlm_spme_fm * 100^(-l/2)`: the boundary rescale holds every presented number in `b` units | `fission.sh`, `minimal.sh` golden within tolerances |
| 5 | units flip | drop the internal rescale: the inertia chain (`Qsp`, `Ksum`, `calc_Q20`, the LAPACK inversion, the stored `collective_inertia`/`M1`/`M2`/`M3` arrays) runs in `fm` units end to end. The OUTPUT boundary restores the historical numbers for downstream users (amended 2026-11-19): `print_collective_inertia` and the inertia file (`write_inertias` in IO.f90) present every number in `b^{l/2}` units - the tensor element `I(i,j)` multiplied by `100^{(l_i+l_j)/2}`, the intermediate matrices `M_n(i,j)` divided by the same factor (they scale with `Q_i Q_j`, the inertia with `1/(Q_i Q_j)`). Printed and file values, their convention strings and the `fission.sh` references are therefore unchanged | `fission.sh` with unchanged references; `minimal.sh` golden |

`Ksum_Mij_HF/BCS/HFB`, `calc_Q20` and the LAPACK inversion are
deliberately untouched in this step beyond the source of `Qsp`.

### 13.4 Validation and risks

- Oracle agreement to machine precision modulo summation order (BLAS vs
  the old scalar loops - the golden tolerances of `golden_diff.sh` exist
  for exactly this reassociation drift).
- Parity-mask correctness: masked-init unit tests plus the NLO-P oracle
  run - the old routine's `$PBROKEN` diagonal-blocks path is the reference
  there.
- No available config breaks Rz today (all four SYMSTRINGs contain 'Rz'),
  yet the mask derivation is generic: an Rz-broken build clears bit 0 and
  odd-m operators act within the merged signature blocks - same rule, no
  new code.
- The units flip leaves every presented number unchanged (row 5, amended
  2026-11-19): the fm-based internal chain and the b-units output boundary
  agree with the legacy chain up to floating-point reassociation only, well
  inside the `fission.sh` tolerances; the `fission.sh` reference arithmetic
  of the original row 5 is no longer needed. The one internal consumer of
  the stored arrays, `calc_vibrational_correction` (`Tr M3^{-1} M2`), is
  scale-invariant and needs no rescale. `make.inc` stays frozen (the
  trust anchor is untouched).
- MPI out of scope (the sprint is serial-only): construction takes
  `HFBlocks_global` and the dense wrappers assume the whole basis on one
  rank, matching `fission_MOI`'s current inert-under-MPI behaviour
  (`N_inertia = 0`).
- Park the FAM reference BEFORE any `fam.f90` edit: commit 0 precedes
  commit 6.

### 13.5 Deferred (not this step)

- odd-m and Im-operator FAM fields end to end,
- inertia for Im-operator moments (`Ksum`/`calc_Q20` generalisation),
- the optional `$TR` short-circuit for the antisymmetric half,
- deleting the old `Qlm_spme`.

NOTE (2026-12-08, template assessment for the deferred items): the
landed generator already conforms to the family template the
angular-momentum and gradient modules established - params type, init +
fill_blocks build, dense twin, legacy oracle. The deferred odd-m / Im
work is exactly the two template pieces the multipole family still
lacks, and they land on scaffolding with no family-local bookkeeping
left: the doubled-basis sector helpers are shared wavefunctions
machinery since the 15.8 amendment of this date. Two multipole-specific
facts for that step:
- the class table is operator-derived, not family-constant:
  word = mod(m,2) + 2*mod(l,2), HERMITIAN, tau = TAU_EVEN, sty from the
  half - the 15.8 case split carries over unchanged (even m: image-image
  blocks are +stored, the tau sign flip on real numbers; odd m:
  image-image blocks structurally zero by the XOR, the J_x/J_y
  precedent);
- the cost to watch is the operator mesh, not the kernels: an accessor
  is per-(l, m, half) and regenerates SpherHarmMesh (plus the
  reflection-character estimate) per build - cache at the call site,
  the Qlm_spme_params pattern extended, when a consumer needs many
  blocks of one operator. The chamber-weight machinery is
  family-owned and TR-free: image materialisation is TimeReverse of
  the spinor only, no gradient handling.

## 14. Angular momentum operators: the angular_momentum module

Target (agreed 2026-11-19): a new module `src_orig/angular_momentum.f90`
hosting generators of the angular-momentum one-body matrices on
block_matrix - the first producer family since the multipoles of section
13, and the supplier for the rotation consumers of section 6a (the
canonical-basis J-matrix chains of the momentsofinertia/Belyaev
machinery are the first production consumer).

Base conventions recorded on MOCCa's side (user-confirmed 2026-11-19):
- MOCCa's time reversal is FERMIONIC: T**2 = -1 on the spwfs.
- The angmom kernels of wavefunctions.f90 are the authoritative ME
  implementations; the generators below wrap them verbatim as values
  per stored pair, so the legacy dense loops of
  `calcJ2andBelyaev_HFB` are themselves the A/B oracle (the step-3
  precedent: generator vs moved legacy path).

### 14.1 The five operators

| object | word | herm | sty | kind | stored numbers | kernel | measured mirror (14.3) |
|---|---|---|---|---|---|---|---|
| `J_x` | 1 | HERMITIAN | STY_EVEN | +1 symmetric | `Re <i,J_x,j>` | `angmom_x_real` | symmetric, 7.8e-15 (NLO-T) |
| `J_y` | 1 | HERMITIAN | STY_ODD | -1 antisym. | `Im <i,J_y,j>` | `angmom_y_imag` | antisymmetric, 2.1e-15 (NLO-T) |
| `J_z` | 0 | HERMITIAN | STY_EVEN | +1 symmetric | `Re <i,J_z,j>` | `angmom_z_real` | symmetric, 2.5e-14 (NLO) |
| `J_x.T` | 0 | HERMITIAN | STY_EVEN | +1 symmetric | `Re <i,J_x T,j>` | `angmom_xt_real` | symmetric, 7.5e-15 (NLO-T) |
| `J_y.T` | 0 | ANTIHERMITIAN* | STY_ODD | +1 symmetric | `Im <i,J_y T,j>` | `angmom_yt_imag` | symmetric, 2.1e-15 (NLO-T) |

MEASURED (2026-11-19, the kernel-transpose oracle of 14.3, O16/SLy4
unit state, maxiter=0): every tagged kind above agrees with the
kernel-measured mirror in every build with stored pairs; the table's
kinds are test assertions that PASSED, not assumptions. In TR-conserving
builds the honest word-1 objects are structural zeros (the odd-m
precedent): 0 stored blocks on NLO for J_x/J_y, exactly as predicted.
NLO-P (frozen -O3): J_z and both folds symmetric at 8.9e-16 / 1.1e-15 /
4.8e-16, on the merged-parity diagonal blocks - the parity-masked case
covered; the word-1 honest objects are structural zeros there too.

- Honest trio: `J_x`/`J_y` flip q(Rz) (word 1), `J_z` conserves it
  (word 0); all three are parity-even and isoscalar (bits 1, 2 clear);
  J_y is the STY_ODD member per the character table of section 2a. In
  TR-conserving builds the word-1 partners of every stored sector are
  empty, so honest `J_x`/`J_y` come out structurally zero there - the
  odd-m multipole precedent, no special case.
- Folded pair: with only q(Rz) = +i stored, the TR-conserving consumer
  (`calcJ2andBelyaev_HFB`, `$TR` branch) needs the time-reversal-folded
  objects `<i, J_mu T, j>` the `t` kernels implement. Both are word 0
  (T and J_mu each flip the signature, the composite preserves it) and
  live within the stored +i sectors. The composite is HERMITIAN as an
  operator (user-accepted 2026-11-19): with MOCCa's FERMIONIC time
  reversal, T**2 = -1, the chain
  ` (J.T)^dagger = -T**2 (J.T) = +(J.T)` holds - and the ORACLE
  confirms it operationally: both folded kernels measure SYMMETRIC
  storage (kind +1). The section-2a (herm,sty)->kind machinery does NOT
  transfer to the antilinear composite - the sty-odd member `J_y.T`
  combines a symmetric kind with sty = STY_ODD, so its `herm` input is
  the kind-completing sign `herm = kind * sty` (marked * in the table):
  a storage label, not the physical adjoint class. `J_x.T` carries the
  plain HERMITIAN label. The empirical arbiter of every kind sign is
  the kernel-transpose oracle of 14.3.
  NOTE (open, user to resolve): the labelling convention itself -
  expressing the measured folded kinds through the overloaded `herm`
  input - is PROVISIONAL. Whether it stands permanently, or the type
  grows an honest folded-composite constructor that does not reuse
  `herm` for a non-adjoint sign, is Wouter's decision; either way the
  oracle remains the arbiter of every kind sign, never re-derivation.
  RESOLVED 2026-12-07 (commit 08780ae2, section 3 amendment): the
  ANTIHERMITIAN* row above is retired - the twins init lin = ANTILINEAR,
  herm = HERMITIAN (the antilinear adjoint class, the fermionic-T
  theorem), kind = herm = +1 as measured. The table keeps the
  historical labels as the record of the measurement era.
- `J_z` needs no folded twin: the `$TR` branch consumes honest
  `angmom_z_real` within the half (J_z preserves the grading).

### 14.2 Convention audit (outcome 2026-11-19: the fill is NOT bugged)

The earlier suspicion that the `$TR` fill `jx(jj,ii) = jx(ii,jj)`
(momentsofinertia.f90:832) was a sign bug (the asserted ANTIHERMITIAN x
STY_EVEN classes of K_x demanding an antisymmetric fill) was REFUTED by
measurement and A/B:

- The kernel-transpose oracle measures BOTH folded kernels SYMMETRIC
  (14.1 table) - the symmetric fills of `calcJ2andBelyaev_HFB` are
  correct, and the composite is Hermitian as an operator (14.1, the
  user-accepted chain with fermionic T).
- An attempted antisymmetric fill was A/B-tested with `symmetries.sh`
  (Mg24/SLy4/HFB constrained, the four NLO-family executables): in the
  pre-change run the routine's two internal definitions of
  `<J^2> - <J>^2` (pairing cutoff vs collective) agree on every
  component and the constrained Belyaev run converges to
  I_B(X) ~ 0.9295; with the antisymmetric fill alone EXACTLY the
  x-consuming rows move - the two `<J^2>-<J>^2` definitions split on X
  (pre-change 1.4880 both ways; broken 6.8473 vs 2.2486) and the Belyaev
  X rows move 0.9295 -> 3.2213, with the Y/Z rows
  bit-identical. The fill and the `$TR` consumer algebra are a coherent
  pair; the source was reverted, no production line changed.

The measuring oracle printout in the unit arm is the permanent arbiter:
any future claim about folded kinds re-runs it, never re-derives.

### 14.2b The angmom opposite-half purity prints (RESOLVED 2026-11-19)

The claim in the code, verbatim - the block comment above the
j-matrix fill of `calcJ2andBelyaev_HFB` (momentsofinertia.f90, two
branches, `$NTR` lines 774-775 and `$TR` line 792):

    jz_ij is a always a real number, and only non-zero if i and j are
    in the same 'half' of the basis (...)
    jz_ij and jx_ij are always real, and jy_ij is always imaginary.

This is not a free-standing comment: it is the COMPLETENESS premise of
the storage - section 2a's corollary for J_z (HERMITIAN x STY_EVEN):
with goodqn bit 3 set (STy conserved, every config in the tree) every
matrix element of J_z over the stored basis is purely real, the stored
`Re <i,J_z,j>` half is the complete operator, and `Im <i,J_z,j>` is
identically zero.

The measurement (angular_momentum_testing purity print, 2026-11-19,
O16/SLy4 unit state, maxiter=0): `angmom_z_imag(psi_i, psi_j, dwf_j)`
under the SAME calling convention that the arm validates for
`angmom_z_real` (stored spinors, HFdpsi or fresh Derive_* gradients)
returns values of the SAME ORDER as the real half, in every build:

    NLO   : opposite-half max 1.4146   vs stored-half max 1.9146
    NLO-T : opposite-half max 0.8594   vs stored-half max 1.6500
    NLO-P : opposite-half max 0.8064   vs stored-half max 1.0000

The tension is sharp: if `angmom_z_imag` is what its name says - the
imaginary half of `< wf2 | J_z | wf1 >`, and a structural reading of
its spin and orbital terms against the complex product supports that
reading - then the measured O(1) contradicts the identically-zero
claim and the section 2a completeness argument behind the whole
stored-half model. x and y are in the same position (`angmom_x_imag`,
`angmom_y_real`, also O(1), also production-dead: the arm is their
first caller). NOTHING in production is affected whatever the answer:
the stored real halves are mirror-oracle-clean, and the dead kernels
have no consumer. The arm PRINTS the magnitudes, it does not judge
them.

Two candidate resolutions, deliberately not adjudicated here:

(a) REDUCED-MESH ARTIFACT (suspected, UNVERIFIED): the purity
    evaluation integrates one chamber of the folded mesh with the dv
    multiplicity, exactly like the generator fills - valid only for
    component-pair products UNIFORM across chambers. The
    opposite-half products are precisely the cross-parity terms the
    multipole chamber-weight table (13.1) assigns weight ZERO: they
    cancel across the fold planes in the full box, so the true
    Im <i|J_z|j> is ~0 as the comment claims, and the naive
    single-chamber integral produces the O(1) residue. On this
    reading the premise stands, the kernel is worthless as called on
    the reduced mesh, and no bug exists - only a trap.

(b) GENUINE KERNEL BUG or packing-convention mismatch in the dead
    kernel: the premise then needs re-examination wherever the
    comment feeds consumer algebra.

The same-halves reading holds for the opposite-half kernels of the
honest x/y components (`angmom_x_imag`, `angmom_y_real`): also
production-unreferenced, also O(1) on the reduced mesh, same two
candidates, same deciding test.

RESOLUTION (2026-11-19, audit + deciding test both executed):

A term-by-term rederivation of all three dead kernels against the
packing conventions pinned by the validated kernels themselves
(spin_z_real, angmom_z_real, angmom_z_quad's action convention,
angmom_x_real, and angmom_y_imag - the production-validated imaginary
half) found:

- `angmom_z_imag`: CORRECT. Every spin and orbital term is exactly
  Im < wf2 | J_z | wf1 >. No bug.
- `angmom_y_real`: CORRECT. The honest Re half of the STY_ODD J_y.
- `angmom_x_imag` (and its clone `spin_x_imag`): the spin part's
  down-bra/up-ket block was mistranscribed - it carried the sigma_y
  pairings (wf2(3)wf1(1), wf2(4)wf1(2): the pairing angmom_y_imag
  correctly uses for y) dressed with x-style antisymmetric signs,
  instead of the honest
      Im[ conj(d_down) c_up ] = wf2(3) wf1(2) - wf2(4) wf1(1),
  thereby also breaking the pointwise mirror-antisymmetry of the
  imaginary half. FIXED; the up-block, the entire orbital part and
  angmom_x_real were and are correct. Both kernels are now
  banner-annotated as caller-less (the arm's purity print is
  angmom_x_imag's only reference in the tree; spin_x_imag has none).

The deciding test IS BUILT: the check_fullbox / fullbox_angmom_me
pair in angular_momentum_testing - the 13.1 step-4 full-box
reconstruction extended to the derivative-and-spin family. Spinors
are extended across the fold planes with the sx/sy/sz per-component
signs, gradient fields with the additional chain-rule sign (-1)^flip
per differentiated axis, the operator's coordinates are the mirrored
COM-shifted mesh values per chamber, the spin part follows the Pauli
structure, cell volume dv/2^nch. Per sampled pair of every stored
block it JUDGES two facts: identity (the main half is
chamber-uniform: the full-box quadrature equals the kernel evaluation
on the single stored chamber) and the STy zero (the opposite half
vanishes over the full box). The oracle's chamber algebra reproduces
the validated kernels term-by-term on the unflipped chamber, so the
identity judgment validates the oracle itself - the trap of this
section cannot be re-set silently.

VERDICT (2026-11-19, O16/SLy4 unit state, maxiter=0, the moments-suite
scenario; x/y honest are structural zeros in NLO and NLO-P - the
odd-m precedent - so their pairs live in NLO-T only):

    build  comp  pairs  identity max  opposite-half max
    NLO    z     260    1.6e-14       2.1e-17
    NLO-T  x      68    2.3e-14       1.4e-17
    NLO-T  y      68    1.7e-14       2.1e-17
    NLO-T  z     136    1.6e-14       1.0e-17
    NLO-P  z      72    7.3e-15       2.1e-17   (merged-parity blocks)

Candidate (a) CONFIRMED on every measurable case: the full-box
Im <i|J_z|j> vanishes at the 1e-17 level in every build while the
same kernel returns O(1) on the single stored chamber - the purity
prints measured chamber residues all along. The mechanism is
per-term and explains both halves at once: on the stored +i sign
patterns every opposite-half term is fold-odd (the spin term
wf2(1)wf1(2) carries x-character sx(1)sx(2) = -1; the orbital term
wf2(1) y d_x wf1(1) carries sx(1) x (-sx(1)) = -1 - a derivative
flips the fold sign) while every main-half term is fold-even - which
is exactly why the main half is valid on the reduced mesh without a
weight table and the opposite half is not (the 13.1 chamber-weight
zero, term by term). The premise "jz_ij is always a real number" is
JUDGED GREEN, never assumed; the purity print is relabeled as
residues and the arm fails loudly if either judgment breaks. The
nabla analogue of section 15.6 remains open - the derivative family
has no full-box oracle yet, and this machinery is its ready template.
No production line changed at any point: the fixed kernels remain
caller-less.

### 14.3 Module shape, marker policy, validation

- `src_orig/angular_momentum.f90`: plain Fortran, like
  block_matrix_module free of `$`-markers; takes the angmom kernels
  from wavefunctions; generators built as
  `new_block_matrix`-style constructors
  (`init(HFBlocks_global, word, herm, sty, goodqn)` per the 14.1 table;
  the sugar itself has since been dropped, section 5)
  with block_filler callbacks looping the kernels over the stored
  pairs of each block (the kernels are per-pair pure functions; no
  dgemm restructure is attempted - performance equals the legacy
  loops). Wiring: MF_SRC/FAM_SRC in the Makefile and
  `no_process_files` in src_heph/preprocess.py.
- Marker policy (agreed 2026-11-19): the folded generators EXIST in
  every build and the module stays marker-free; their CALLERS gate -
  only `$TR`-marked consumers construct the folded pair. Dead code in
  the TR-broken builds by construction, not by preprocessing.
- Validation:
  *) kernel-transpose oracle: per component, the kinds are settled
     numerically - `K(wf_i, wf_j)` vs `K(wf_j, wf_i)` measured by the
     kernels themselves on real states fixes the relation A_ij =
     (+/-) A_ji per component. The kind signs of 14.1 become test
     assertions, not assumptions. Runs in every build (kernel
     property); the folded objects' CONSUMER chain is TR-only, but
     the sign checks do not need the TR data model.
  *) legacy A/B: the existing dense loops of
     `calcJ2andBelyaev_HFB` remain in place as the oracle until the
     consumer migration; the moved path must be bit-identical for
     `J_z` within any block and for the `$NTR` honest fills.
  *) partner-consistency checks: `A(s',s) = kind * A(s,s')^T` per
     stored block, both kinds, all three builds; XOR block-coverage
     against the words of 14.1.
  *) full-box reconstruction oracle (2026-11-19, the deciding test of
     14.2b, now part of the arm): check_fullbox judges, per sampled
     pair of every stored block of the honest trio, the chamber-
     uniformity identity of the main half and the STy zero of the
     opposite half; its chamber algebra reproduces the kernels on
     the unflipped chamber, so the identity judgment self-validates
     the oracle.
  *) unit arm placement: beside the moments net (moments_testing or
     an angular_momentum_testing module), armed by the `unit_test` flag
     of &mesh/ per the §13 test infrastructure.

AMENDED 2026-11-20 (D-7, second round): the FAMILY INTERFACE COLLAPSES
to the section-15.8 shape - three public generators (honest J_x, J_y,
J_z) plus one accessor of the get_nabla_block shape serving any block
of the complete doubled-basis matrix; the folded pair demotes behind
it. The twins were eager sibling entry points of the pre-15.8 landing
(row 2 predates the implicit contract); under the 15.8 packaging note
they are materialisations the accessor serves anyway, so Jt_spme_matrix
retires as a public entry once its callers and the arm migrate.
Requests reach consumers packaged as the named twins - legacy loop
shapes and A/B gates unchanged. The angular-momentum accessor is the
preamble to the row-3 consumer migration, so calcJ2andBelyaev_HFB's
`$TR` branch consumes fold content through the same route
CompCOMCorrection does; the gradient family is already there
(get_nabla_block) and only the demotion remains.

Measured at the landing (2026-11-20, the unit arm on O16/SLy4,
15.9 row 2 commit): accessor fold packaging identical to the arm's
t-kernel twin construction - max deviation 0.0, bit for bit, on both
NLO and the parity-merged NLO-P (the masked effective-word gate
serving there) - the materialised-image honest kernel reproduces the
t-kernel arithmetic exactly; the J_z image-image algebra armed by the
tau both-ways check at 4.4e-16 (NLO) / 1.1e-16 (NLO-P); NLO-T carries
no image sectors and the accessor is not exercised there by design.
The gradient twin survives as the PRIVATE engine of Nabla_half_fm -
the CompCOMCorrection production lane - asserted equal to the arm's
own twin construction at 0.0 everywhere it runs.

AMENDED 2026-11-20 (D-8, commit e3501416, the row-3 landing): the scenario-blind dense
packaging Jmu_spme(mu) joins the angmom family's public interface -
honest word-1 generators while T is broken, the TR-folded composite
per stored sector while T is conserved, J_z honest always, the choice
read off goodqn bit 4 INSIDE the producer (the D-8 constraint: no
Hephaestos marker, no folded flag, no scenario branching at the
consumer). It is the J analogue of Nabla_half_fm minus the folded
argument the gradient entry still carries.

AMENDED 2026-12-08 (D-8 follow-up, SPRINT row 25): the gradient entry
loses that last folded argument. Nabla_half_fm(mu, spwf_basis) is
scenario-blind - honest \nabla_mu for z in every build and for x/y
while T is broken, the TR-folded composite for x/y while T is
conserved, the choice on goodqn bit 4 inside the producer - and the
`$TR`/`$NTR` gate at the CompCOMCorrection call site
(functional_energy) disappears; the Psp call loses the explicit
.false. The arm's explicit folded access moves to the public
NablaT_half_fm reference (no production consumer), and check_halffm
additionally asserts the scenario-blind lane serves the twin while
bit 4 is set - measured 0.0 on NLO and NLO-P, skipped by design on
NLO-T. The `$TR`/`$NTR` contraction gates of calcJ2andBelyaev_HFB
(J2_pairing_cut loops) are NOT this amendment: they encode distinct
physics (half- vs full-density weights, folded x/y terms only while
T is conserved) and stay parked on D-5 by user direction.

AMENDED 2026-12-08 (the step-22 defect fix): the family interface is
three public honest generators (`Jmu_honest_matrix`, the 2026-11-19
`Jmu_spme_matrix` renamed so every call site declares its intent) plus
the scenario-blind BLOCK packaging `Jmu_spme_matrix(mu, me)` - the
block twin of the dense `Jmu_spme`, serving the honest generators while
T is broken and J_z in every build, the TR-folded composite per stored
sector while T is conserved (the 2d classes: word IEOR of the honest
one, antilinear-hermitian kind +1, sty carried over, the family tau;
fill through the accessor's stored-row / image-column blocks). The
dense `Jmu_spme` is its `dense()` expansion; the arm's twin check now
also judges the blind packaging against its own t-kernel
transcription, and the internal honest uses (get_J_block's
stored-stored service, the window comparison) moved to
`Jmu_honest_matrix`.

### 14.4 Sequencing (one commit per row)

| # | Commit | Contents | Regression net |
|---|---|---|---|
| 1 | ~~K_x fill fix~~ | CANCELLED by the 14.2 audit: the symmetric fill is correct (measured); no source change, no commit |
| 2 | generators | LANDED 2026-11-19: angular_momentum.f90 (the five generators with the measured 14.1 classes), build wiring (MF_SRC/FAM_SRC, no_process_files), the unit arm `angular_momentum_testing.f90` (kernel-transpose oracle, partner checks, structural-zero and purity prints, legacy A/B check) armed from Run_MOCCa beside run_moments_tests | arm green on NLO / NLO-T / NLO-P on the frozen make.inc (2026-11-19; debug-profile NLO-P is unusable per the known pre-existing coulomb-folding OOB, AGENTS.md open item); golden minimal NLO 4849/4849 bit-identical (the arm runs only when unit_test is armed); block_matrix net untouched; mf+fam of NLO/NLO-T/NLO-P and mf of NLO-TP compile clean |
| 3 | consumer migration | LANDED 2026-11-20: `calcJ2andBelyaev_HFB` builds jx/jy/jz from the scenario-blind Jmu_spme - honest trio while T is broken, honest J_z plus the folded pair while T is conserved, chosen by goodqn bit 4 inside the producer (D-8: the fill source is marker-free; the contraction `$TR`/`$NTR` weight gates and the cantransfo path remain, the latter for the §6a row; the serial semantics and the dropped j-matrix MPI reductions follow the generator model, design 12) | fam NLO compile; inertia smoke symmetries.sh SLy4 (four builds, cross-build consistency 0 deviations) with a pre-migration worktree A/B: all four logs bit-identical in physical content (fold, masked-fold and honest paths) - timers and 1e-15 commutator residues only; golden minimal NLO 4849/4849 identical; block unit net 50260/0. fission.sh stays the heavy gate at the end of the rotation chain |

Consumers further downstream (Bogoliubov J20/J11 images, qp machinery)
belong to the qp-bookkeeping discussion deferred from section 6a and
stay out of this module's scope.

### 14.5 The diagonal-only fill path and the spwf-property migration (D-9 of 2026-12-08)

The last mesh-space J-matrices of the pre-refactor code - the per-spwf
diagonals `HF_J`, `HF_JTR`, `HF_JTI` (and their can_* twins) filled by
`update_spwf_properties` in wavefunctions.f90 - move onto the block
machinery by REBUILD, not by relocation (user directive: the angmom and
spin kernels stay in wavefunctions.f90; angular_momentum.f90 only gains
producers).

Type level (block_matrix_module): an optional `diagonal_only` init
input. Semantics: only the sector-diagonal blocks (srow = scol) of the
object's pairing survive - for a word-1 object no block survives at all,
the honest J_x/J_y diagonals are structurally zero in every build (Rz is
good in every build, a signature-flipping operator cannot have diagonal
matrix elements). The surviving blocks keep their (m,n) storage, but the
fill visits only the in-block diagonal elements - the derivative work per
column dominates the kernel cost, so the saving is the O(n) vs O(n^2)
kernel-invocation count. A `diag` accessor hands the consumer the
diagonal element of a global index; off-diagonal reads of a
diagonal_only object are a programming error and stop.

Producer level (angular_momentum.f90): `Jmu_spme_diagonal(mu, me)`,
serving the printing convention of the spwf property tables - the
T-FOLDED composite diagonal for the flipping components (x: Re
<i|J_x T|i>, y: Im <i|J_y T|i>) in every build, honest J_z for the
conserving one. This is deliberately NOT the Jmu_spme scenario split:
the legacy tables print the folded composite as "Jx"/"Jy" in TR-broken
builds too. Fill routes per scenario: with goodqn bit 4 set, the fold
blocks of the composite - the stored-row / image-column service of
get_J_block, whose in-block diagonal IS the legacy t-kernel value
(measured, the 14.3 packaging note); with bit 4 clear, the t-kernels
directly on the stored pairs (the composite is then an ordinary
sector-diagonal object over the fully stored basis). Honest J_z always
by the honest kernel diagonal.

Frame: update_spwf_properties_CAN runs for HFB runs only (the
PairingType == 2 gate) - and there the canonical basis genuinely
differs from the HF basis, so the CAN J-family slots take the FULL
fill plus `rotate` by cantransfo (the identity rotation in the
efficientHFB in-place convention, where hfpsi itself is transformed
and cantransfo reset). The HF/BCS cases where the canonical
transformation is trivial never reach that wrapper. The
perform_transfo = .true. branch of the HF call (diagsphamil =
.false., e.g. the pairingscheme = 1 cranked runs) integrates in the
HFtransfo frame; its block route is the FULL fill plus `rotate` by
the sym_rotation built from HFtransfo (A' = U^T A U, the step-22
machinery), then the diagonal - the same flop order as the legacy
in-place rotate-integrate-unrotate dance, no cost regression.
AMENDED 2026-12-08 (the cranking A/B): the first landing filled the
CAN slots stored-frame, wrong for every HFB run - the canonical
tables and, through the Jz constraint readjustment, the cranked
trajectory itself drifted percent-level. The cantransfo rotation
is mandatory in that wrapper; measured back to agreement on the
cranking J/gradient scenarios.

Out of the rebuild by physics (D-9): J^2/JJ stay on the mesh quad
kernels - a block J.J product presumes the truncated basis resolves
J|i>, the Q^2 argument, and the mesh double-derivative integrals are
exact; the spin diagonals stay mesh - no design section yet. The
t-kernels (angmom_xt_real / angmom_yt_imag) demote to oracle-only
references of the testing arm once the migration lands.
calcJ2andBelyaev_BCS/HF need the full off-diagonal content, so they
take the Jmu_spme dense route (the step-20 pattern), NOT the diagonal
path; update_qp_angmom stays as is, reading the HF_J diagonal that the
same migration now serves from the block side.

Sequencing (one commit per row): row 1 = the diagonal_only init + diag
accessor + block unit net; row 2 = the Jmu_spme_diagonal producer + arm
assertions against the t-kernels; row 3 = the update_spwf_properties
migration (HF and CAN slots, both transfo branches), gates golden
minimal + symmetries.sh A/B + moments net; row 4 = the BCS/HF Belyaev
loops on Jmu_spme dense, gates fission.sh A/B vs the pre-migration
binary + blocking.sh.

Measured at the landing (2026-12-08, this checkout's gfortran 13.3
-O3 sandbox; references keyed to astropc19 are not comparable here -
every judgment is an A/B against a worktree build of the pre-step
commit): block unit net 52060 checks / 0 failures, refusal scenarios
1-14 (13/14: dense/rotate on diagonal_only objects); the arm's
diagonal test identical on NLO (fold route), NLO-T (t-kernel route)
and NLO-P, the identity-rotation service exact; minimal NLO A/B
bit-identical in physical content (timers only); the moments suite
green on all three builds (HF) and the BCS maxiter-40 log
content-identical; cranking.sh NLO-T - the J/omega/gradient Mg24
scenarios - passes its own hardcoded checks on the migrated build
and all three final energies match the anchor to 9+ digits, the
iteration stream drifting at reassociation level (gradn/Jz residual
last digits), the canonical per-spwf tables at degenerate-
representative level; the first landing's stored-frame CAN defect is
recorded above. The J2(z) $NTR HF double count (registry item 068,
user-directed fix in row 4) shows in the A/B as the one deliberate
J2_pairing_cut(3) delta; Belyaev(3) unchanged everywhere.

### 14.6 The spin family in angular_momentum (user direction 2026-12-08)

The spin observables of the spwf property tables (the `spin`, `STR`,
`STI` slots of update_spwf_properties) move onto the block machinery
as a THIRD FAMILY inside angular_momentum.f90 - not a third module:
they are printing/diagnostics only, not important enough for a
parallel rebuild (user direction). The honest trio S_x/S_y/S_z and
the TR-folded composites are the exact structural mirror of the J
family: same symmetry words (x/y flip the z-signature, z conserves
it), Hermitian, parity- and isospin-even, tau = -1 (T S T^-1 = -S),
STY_EVEN for x/z and STY_ODD for y; the spin kernels of
wavefunctions.f90 are the per-pair value source, with no gradients
anywhere (the spin operators are algebraic in the spinor components)
- the one structural difference from the J fillers.

Interface, mirroring the J family: `Smu_honest_matrix` /
`Smu_spme_matrix` (scenario-blind, D-8), `get_S_block` (the
retrieval contract in the spin shape - honest kernels on
materialised T-images, the S_z image-image blocks by the tau sign
flip), `Smu_spme_diagonal` (the printing convention: composite
diagonal for x/y in every build, honest S_z) and
`S_spwf_properties(spin, STR, STI, R)` serving the mocca.f90
wrappers' two frames (stored-basis diagonal, or full fill plus
rotate). The kind signs are assertions of the unit arm's mirror
oracle (the test_spin block: sampled-pair mirror measurement per
component, the fold route asserted against the t-kernel sign
tables), never assumptions - the 14.1 discipline carried over.

Validation when the machine frees up: the spin arm block green on
NLO/NLO-T/NLO-P; minimal NLO A/B (the per-spwf SxT/SyT/Sz columns);
the cranking NLO-T A/B for the HFB canonical slots; 4-config
compile. The spin t-kernels demote to oracle-only references, like
the angmom ones.

Measured at the landing (2026-12-08, same sandbox and A/B method as
14.5): 4-config frozen -O3 mf compile + NLO fam compile 0 errors;
the test_spin arm green on all three builds - the mirror oracle
measures the assumed kinds, the diagonal producers identical to the
legacy per-state kernels state by state (fold route NLO/NLO-P,
t-kernel route NLO-T), both service routes exact; minimal NLO A/B
vs the pre-step anchor bit-identical in physical content (timers
only); cranking.sh NLO-T vs a worktree build of the pre-step
commit: ALL THREE scenarios bit-identical through the whole
trajectory, timers and banner excepted - the spin slot arithmetic
reproduces the legacy per-state kernels exactly, including the
rotated canonical slots of the HFB runs. The first arm drive
failed on a test-side omission (the identity-rotation check read
untouched slots without zeroing them first - denormal garbage,
not a producer defect); the heavy gates stay with CI per the
standing direction.

## 15. Gradient operators: the linear_momentum module

Target (agreed 2026-11-19, design stage): the single-particle matrix
elements of the gradient operator family migrate from densities.f90's
`CompNablaMelements` to block_matrix generators in a new marker-free
module `src_orig/linear_momentum.f90` - separate from the
angular_momentum module for now, to be merged with it once both exist
(user decision; both wrap wavefunctions.f90 kernels and both carry the
folded pair of section 2d). The legacy routine stays in place, verbatim,
as the A/B oracle until a deletion-gate decision, the section 13.2
precedent. MPI is DROPPED in the generators (user decision): the sprint
is serial-only, the type is single-node by design, and the routine's own
TODO already listed "removing the MPI, as this is functionality that is
not currently used". The legacy routine keeps its MPI machinery for as
long as it exists, so the deletion gate is the only place MPI users lose
anything.

### 15.1 What CompNablaMelements actually computes (audit 2026-11-19)

The function advertises `NablaMElements(3,2,nwt,nwt)`, but only three of
the six `(mu, half)` slots are ever filled, each with the partner
triangle written by a sign:

    (1,1) : Re <i|\nabla_x|j>  , partner fill MINUS (antisymmetric)
    (2,2) : Im <i|\nabla_y|j>  , partner fill PLUS  (symmetric)
    (3,1) : Re <i|\nabla_z|j>  , partner fill MINUS (antisymmetric)

one stored half per component, exactly as the classes of section 2a
demand; the other three slots stay zero in every build (goodqn bit 3 is
set in all current configs). The `$TR`/`$NTR`/`$PBROKEN` branch maze is
the masked-XOR pairing of section 2c hand-rolled:

- honest `\nabla_z`, word 2 (P-odd, Rz-even): block pairs 1-3 / 2-4 in
  every build; the `$PBROKEN` within-block loops are the parity bit
  cleared in the mask, the diagonal case of the same word.
- honest `\nabla_x`/`\nabla_y`, word 3 (P-odd, Rz-flipping): `$NTR`
  loops over pairs 1-4 / 2-3; the `$PBROKEN $NTR` 1-2 loop is word 3
  masked to 1 by the parity-broken mask.
- the `$TR` hidden_TR loops are NOT honest operators at all: they
  compute the section 2d folded pair `\nabla_x.T`/`\nabla_y.T` (word 2)
  over the same block pairs 1-3 / 2-4 as `\nabla_z`, plus the `$PBROKEN`
  diagonals.

The load-bearing wart: the SAME array slots hold honest matrix elements
in `$NTR` builds and folded ones in `$TR` builds. The migration
dissolves this semantic overload into named generators, and consumers
request honest-vs-folded by construction, per section 2d. No fill-bug
suspicion arises here (and the 14.2 audit dissolved the angmom one
anyway): the sign of every partner fill matches the kind demanded by the
classes below - but per the amended section 2d the folded kinds are
MEASURED by their own kernel-transpose oracle before they arm, not read
off the class rule (the angmom precedent: the asserted classes were
wrong while the fills were right).

### 15.2 The five generators

| object | word | herm | sty | kind | tau (15.8) | stored numbers |
|---|---|---|---|---|---|---|
| `\nabla_x` | 3 | ANTIHERMITIAN | STY_EVEN | -1 antisym. | +1 (T-even) | `Re <i,\nabla_x,j>` |
| `\nabla_y` | 3 | ANTIHERMITIAN | STY_ODD | +1 sym. | +1 (T-even) | `Im <i,\nabla_y,j>` |
| `\nabla_z` | 2 | ANTIHERMITIAN | STY_EVEN | -1 antisym. | +1 (T-even) | `Re <i,\nabla_z,j>` |
| `\nabla_x.T` | 2 | HERMITIAN | STY_EVEN | +1 sym. | +1 (inherited) | `Re <i,\nabla_x T,j>` |
| `\nabla_y.T` | 2 | ANTIHERMITIAN | STY_ODD | +1 sym. | +1 (inherited) | `Im <i,\nabla_y T,j>` |

AMENDED 2026-11-19 by the mirror oracle at the first unit-arm run: the
folded x row drafted here as ANTIHERMITIAN x STY_EVEN (kind -1, after
the legacy in-loop partner fill) was measured SYMMETRIC - max
|a_ij - a_ji| ~ 5e-15 against max |a_ij + a_ji| ~ 0.7 - and the tags
follow the arbiter (section 2d's own rule): folded `\nabla_x.T` is
HERMITIAN x STY_EVEN, kind +1. Exactly the J family's story: the
legacy's transposed-position fill carries a sign bug for the
composite (the 14.2-style wart; class tags drafted from it inherit
the bug), invisible to every consumer because CompOMCorrection
contracts squares. The folded y row was confirmed as drafted. Both
folded objects now carry the same per-component (herm, sty) shape as
the landed angular-momentum family's K_x / K_y.
AMENDED 2026-12-07 (commit 08780ae2): with the lin field (D-1
resolution, section 3) the folded rows' herm is the antilinear adjoint
class - HERMITIAN for both twins, lin = ANTILINEAR, kind = herm = +1
symmetric as measured; the ANTIHERMITIAN kind-completing label of the
nabla_y.T row is retired.

- The tau column is the time parity of section 15.8's mechanism 1:
  the gradient as written is time-EVEN (T antilinear means the i of
  p = -i(nabla) carries the momentum's time-oddness), user-confirmed
  2026-11-19; the composites inherit it via
  T(OT)T^{-1} = tau(O)(OT). The oracle check (one image-image block
  computed both ways) remains the standing arbiter before the algebra
  path arms - first measurement 2026-11-19: agrees at 4e-15.

- Classes user-confirmed 2026-11-19: all five antihermitian; the
  per-component characteristics follow the vector pattern of section
  14.1 with the parity bit set (`\nabla` is a P-odd, isoscalar vector;
  `\nabla_x`/`\nabla_y` additionally flip q(Rz), `\nabla_z` conserves
  it). The twins obey the section 2d convention; the kind signs read
  off the legacy fills (antisymmetric Re slots, symmetric Im slot) and
  are settled as test assertions by the kernel-transpose oracle.
- `\nabla_z` has no folded twin with content: honest word 2 -> twin word
  3 -> partner sectors empty in a `$TR` build (every TR-conserving
  build stores the +i half, parity-broken included), the section 2d
  collapse. The honest object serves every such build, like `J_z`.
- Suggested interface (one function per operator, the 14.3 shape):
  `init(HFBlocks_global, word, ANTIHERMITIAN, sty, goodqn)` with a
  `block_filler` callback; kernels are `Transfer_psi`/`Transfer_derpsi
  (direction, TR flag, basis)` - the folded generators pass the TR flag
  the legacy `$TR` loops pass, TimeReverse applied to the transferred
  derivative, verbatim. Like section 14 no dgemm restructure of the
  kernel arithmetic is required, but the block fill MAY materialise
  per-block component arrays and use dense products, the section 13.1
  pattern: the `\nabla_z`/`\nabla_x` Re halves are
  `A = sum_c Psi_c^T (dv) Der_c`; the `\nabla_y` Im half is the crossed
  four-product-per-spin shape of the 13.1 imaginary half,
  `A = Psi_1^T D Der_2 - Psi_2^T D Der_1 - Psi_3^T D Der_4 +
  Psi_4^T D Der_3` with D the dv weight. No chamber-weight table: the
  derivative machinery owns the fold planes and the legacy fill is
  plain `dv*sum(...)`, preserved exactly.
- The generators take the same optional basis argument as the legacy
  routine (`'HF'`/`'CAN'`/`'DEN'`, default `'DEN'`) and fill from
  `Transfer_psi(basis=...)/Transfer_derpsi(basis=...)`. This is
  deliberately NOT a sym_rotation consumer yet - the basis strategy is
  section 15.4.
- Wiring the module per section 14.3: MF_SRC/FAM_SRC in the Makefile,
  `no_process_files` in src_heph/preprocess.py; unit arm beside the
  moments net (moments_testing or a linear_momentum_testing module),
  armed by the `unit_test` flag of &mesh/.

### 15.3 Consumers (audit 2026-11-19)

Four call sites for `CompNablaMelements`, two live:

1. `fam.f90` `get_qpme_op`, `operator_type='zmomentum'` (live): wants
   the full complex `\nabla_z` sp matrix in the HF basis, assembled as
   `f_spme = dcmplx(NablaMElements(3,2,:,:), -NablaMElements(3,1,:,:))`.
   With `\nabla_z` STY_EVEN and goodqn bit 3 set, the Imaginary slot is
   identically zero in every build - so
   `f_spme = -i * dense(\nabla_z stored half)`, complex with zero real
   part. This is the FIRST live use of the section 2a/2c completeness
   claim outside the multipole family: the -i and the hbar convention of
   P_z stay at the call site, the step-5 precedent. Runtime caveat,
   inherited from the operator's word 2: a P-odd response field is not
   representable in parity-conserving FAM builds and is expected to NaN
   exactly as the zcom/l=1 fields do (the parked-anchor criterion); the
   working gate is the NLO-P fam build, per the zcom precedent.
2. `functional.f90` `CompCOMCorrection`, the `COM2body = 1` path
   (live): contracts squared nabla matrix elements against
   `rho_can`/`kappa_can` in the DEN basis. `$TR`: the folded pair plus
   honest `\nabla_z` (engineering factors 1/4 and the factor 2 for
   the TR half-sum kept verbatim); `$NTR`: the honest trio plus the
   `conjugp` double sums (nabla_{i j} nabla_{i bar j bar} against
   `kappa_can`), with the existing stop guard for TR-broken HF.
   All contractions are elementwise and remain consumer-side (section
   6); the migration replaces the SOURCE of the numbers, mainly so
   that the `$TR` branch's request reads as the folded pair by
   construction instead of "slot (1,1) semantics".
3&4. `fam_testing.f90` `test_RP_commutator` and `functional.f90`
   `verify_COM_motion`: dead code (no call sites), migrated alongside
   as in the 4ca0f181 cleanup. verify_COM_motion already does a
   by-hand `cantransfo` rotation of a dense nabla matrix in its HFB
   branch - its migration can foreshadow the section 15.4 audit.

### 15.4 Basis strategy (audit, then rotate - user decision 2026-11-19)

The generator phase fills per requested basis, verbatim legacy
semantics, so every consumer migrates safely without a semantics bet.
Separately, the audit question: is the DEN basis verbatim the HF basis
rotated by `cantransfo` (sector-diagonal per section 6a, `Canonical`
diagonalises per MOCCa block)? If yes, CompCOMCorrection switches to
the HF generators plus sym_rotation(cantransfo) - the FIRST production
consumer of the section 6a rotations, the natural showcase of `rotate`
's metadata preservation. Until the audit says yes, per-basis filling
is the shipped behaviour; `Rsq_spme`-style direct oracles decide the
identity, not an assumption.

### 15.5 Sequencing (one commit per row)

Updated 2026-11-19 for the implicit-retrieval contract of 15.8 and the
tau table of 15.2.

| # | Commit | Contents | Regression net |
|---|---|---|---|
| 0 | scenarios | define `COM2body = 1` scratch states: one NLO (the folded path), one NLO-T HFB state (the honest + conjugp path); run each with the pre-migration binary and keep the logs as reference numbers | none |
| 1 | generators + accessor + unit arm | `linear_momentum.f90`: the three honest generators, the retrieval accessor of 15.8 (stored blocks served as stored, TT blocks by the `TAU_NABLAFAM = +1` sign flip, cross blocks by the TR-flag kernels; the folded twins reachable as its eager packaging), wiring (Makefile + `no_process_files`), the unit arm (kernel-transpose oracle, partner-consistency checks, XOR block-coverage vs the 15.2 words, the tau both-ways image-image check, doubled-basis full traversal against legacy `CompNablaMelements`); serial only (15.6) | the new unit arm on NLO / NLO-T / NLO-P; block_matrix net untouched; mf builds of all four configs compile (fam builds compile the module too - functional.f90 links it); legacy routine untouched |
| 2 | COM correction consumer | `CompCOMCorrection` from the generators: `$TR` = fold content retrieved via the accessor (twin packaging) + honest `\nabla_z`, the fac/4 and 2x factors kept verbatim at first (15.8's connection note governs any later re-derivation); `$NTR` = honest trio + conjugp sums; basis 'DEN' per-basis fill | `COM2body = 1` scratch A/B vs the row-0 reference logs (reassociation-level drift expected); minimal golden bit-identical (`COM2body` defaults to 0) |
| 3 | dead-code consumer | `verify_COM_motion` (mf side) migrated off `CompNablaMelements` | compiles; source-level |
| 4 | deletion gate | the CompNablaMelements deletion decision (with its MPI machinery - they go together) | decision recorded |

Deferred by user direction (2026-11-19): everything FAM-side. The
zmomentum consumer of `get_qpme_op` keeps its legacy
`CompNablaMelements('HF')` call; no fam binaries are parked for this
step; `test_RP_commutator` (fam_testing) stays on the legacy routine
with the deferred fam consumers of 13.5. The zmomentum row as
originally drafted (binary parking, `-i * dense(\nabla_z)`, the
parity-odd NaN criterion) re-attaches to the fam phase when it comes.

Not in this table, deliberately: the DEN-vs-cantransfo audit and the
possible sym_rotation switch of CompCOMCorrection (15.4) - a separate
follow-up step, not a consumer-migration row; and the merge of
linear_momentum with angular_momentum (user direction), which waits
until both modules exist and brings the J family's own tau entries
with it.

STATUS (2026-11-19, evening): rows 1-3 all LANDED. Row 2's A/B
verdicts and the fac/4-2x open question are recorded in 15.6. Row 3
(verify_COM_motion, dead code) also migrated its one
compNablaMElements call to Nabla_half_fm(AX_Z, .false., 'DEN') -
identical content to the legacy slot (3,1) it consumed; gate is
source-level plus the NLO/NLO-T mf compiles. The remaining
CompNablaMelements references are exactly the deferred FAM pair
(fam.f90 zmomentum, fam_testing.f90 test_RP_commutator), the
definition itself, and the unit arm's A/B oracle - i.e. row 4 is now
purely the deletion decision, pending the FAM phase.

### 15.6 Validation and risks

- No golden path exercises this operator family today: `COM2body`
  defaults to 0, no integration script sets `zmomentum`. Net is built
  deliberately (row 0); the legacy routine is the oracle
  (`CompNablaMelements` stays in place verbatim, like `Qlm_spme`).
- Reassociation: legacy fills are scalar per-pair sums, the generator's
  block fill is dense products - expect ~1e-13-level drift of the
  golden-tolerance philosophy, judged per the oracle hook's max
  deviation, not by bit-identity.
- Structural coverage: NLO exercises the folded path and honest
  `\nabla_z`; NLO-T the honest trio with `$PBROKEN` masked lists only
  via config differences; NLO-P the parity-bit-masked diagonal case.
  The honest path needs pairing (HF + `$NTR` stopped by construction),
  so the `$NTR` A/B is an HFB/BCS scratch state.
- Main rewire risk: the `$TR` branch of CompCOMCorrection must receive
  the FOLDED generators, not honest word-3 objects (which are
  structurally zero there anyway - a wrong choice fails loudly as
  zeros, not silently as wrong numbers).
- The DEN-basis audit precedes any sym_rotation consumer (section
  15.4); per-basis filling stays the shipped safety until then.
- MPI behaviour is unchanged for as long as the legacy routine exists;
  dropping it at the deletion gate is a user decision, recorded as such.
- NLO-P bookkeeping (user-confirmed 2026-11-19): a parity-broken build
  does NOT store both signature sectors - the parity blocks MERGE into
  runtime-populated blocks 1, 5 (slots 2, 6 are permitted by the grid
  but carry zero count while T is conserved, so the legacy `$PBROKEN`
  block-2 loops are no-ops). Every stored state is q(Rz) = +i: the
  generators see the same +i-only basis as in NLO, and the
  constructor's `s = block - 1` encoding stands unchanged. The
  occupation row of 2b is amended accordingly.
- OPEN FINDING, measured 2026-11-19 at the first unit-arm run,
  deliberately NOT judged: the "purity" identity of the honest
  generators - opposite half (eta-stripped) blocks vanishing, i.e.
  <STy-|nabla|STy+> ~ 0 - FAILS for the derivative family. Magnitudes
  O(0.2) against a O(0.35) element scale, on both the maxiter=0 and
  a converged state, on the crossed-component pairs. The basis is not
  at fault (the multipole full-box oracle proves STy cleanliness at
  1e-16 on this very machinery), so the suspicion points at how the
  derivative kernels treat the crossed component pairs - the section
  13.1 chamber-weight territory. The angular-momentum family's
  analogue was the same signature and is now ADJUDICATED (14.2b:
  reduced-mesh artifact confirmed, one dead-kernel pairing bug
  fixed); by mechanism the artifact reading is favoured here too.
  ADJUDICATED 2026-11-20 (D-7, 15.9 row 3, commit at SPRINT row 18):
  the derivative family's own full-box reconstruction now exists -
  check_fullbox of linear_momentum_testing, the angmom 14.2b
  template transcribed to the gradient contraction - and judges BOTH
  halves green on every build for every object, honest trio and
  folded pair alike: identity of the main half against the
  single-chamber kernel at <= 2.2e-14 (NLO/NLO-T/NLO-P, O16/SLy4
  unit state), opposite halves <= 2.1e-17 over the full box. The
  reduced-mesh artifact reading was correct and, unlike the angmom
  14.2b case, NO kernel was at fault - the derivative kernels agree
  with the legacy exactly as filled; the O(0.2) single-chamber
  signals are pure residues. One measured convention the
  reconstruction exposed, binding any future chamber-extended image
  state: the T-image's per-component extension signs are the stored
  original's signs routed through TimeReverse's constant component
  mix (spin pairs 1 <-> 3, 2 <-> 4; pi T = T pi with per-component
  real signs) - recorded in fullbox_nabla_me.
- MIGRATION A/B VERDICTS (2026-11-19, row 2 of the 15.5 sequencing):
  the CompCOMCorrection consumer fed from the linear_momentum
  generators (dense twin packaging of 15.8) passes every gate against
  the pre-migration parked binary - the fac/4 and 2x legacy factors
  survive VERBATIM with bit-similar results: $TR (NLO, HF and BCS,
  ph and pp sums) - energies bit-identical, only last-digit DE/DR
  drift at the 1e-16 level; $NTR (cranked Mg24 HFB, honest trio +
  conjugp sums) - body of the logs BIT-IDENTICAL. This A/B validates
  the migration's numerics, NOT yet the tau bookkeeping of 15.8's
  connection note: whether the fac/4 and 2x factors are mechanistically
  the mechanism-1 T-pair mirroring remains unadjudicated (no
  dedicated unit-arm test of the factors was built; any later
  re-derivation is governed by that note).
- Doubled-basis oracle (proposed 2026-11-19 with the section 2d discussion, user reading: the folded composites are the honest matrix
  elements of O between stored rows and the time reverses of the stored
  columns): materialise the T-images as explicit basis states, hand
  `init` a doubled HFBlocks (+i entries copied to their -i partner
  slots; pure XOR, no new type machinery), build the honest O over the
  doubled basis by its honest kernels, and check its stored-stored
  blocks against the honest generator and its cross blocks against the
  twin. This settles the twin class table empirically - the strongest
  arbiter available, subsuming the kernel-transpose checks - and makes
  the identity between the legacy hidden fold
  (`TimeReverse(derivative)`) and the literal matrix element with the
  T-image state (`derivative(TimeReverse)`) a test rather than an
  interpretation.

### 15.7 Deferred (not this step)

- the sym_rotation switch of CompCOMCorrection (after the 15.4 audit),
- folding the multipole family (a section 13.5 decision, if ever),
- deleting `CompNablaMelements` (and its MPI machinery with it).

### 15.8 The complete matrix, implicit (user direction 2026-11-19)

Complete-fill (eager: the generators always materialise every block of
the doubled-basis matrix - was considered as the previous wording of
this section) is rejected in favour of the intermediate the user chose:
the additional matrix elements - those involving the T-image states -
are carried IMPLICITLY, not computed and stored at construction but
RETRIEVABLE by consumers on demand. This extends the philosophy the
type already applies to the Hermitian partner blocks (section 6: one
block per sector pair stored, partners reconstructed at access time to
dense() by the kind sign): the complete doubled-basis matrix of an
operator is a documented CONTRACT backed by three retrieval mechanisms
of increasing cost:

1. Algebra from stored numbers - the computational-gain route
   (reinstated 2026-11-19: the per-family ruling of section 2d bans
   ASSUMING the relation for untested families, not USING it where the
   unit arm confirms it):
   (a) the Hermitian partner blocks, kind sign - the existing algebra
   of dense();
   (b) the image-image blocks of bit-0-clear operators:
       <Tu|O|Tv> = tau(O) * conj(<u|O|v>) - they cost a sign,
       not a fill. tau(O), the operator's time parity
       (T O T^{-1} = tau O), is recorded per operator as a tau column
       in the producer's class table (15.2) - in code, a named integer
       parameter per family in the generator module (the accessor is
       per-operator, so its own code path is the metadata; no runtime
       lookup, no block_matrix component). The value is asserted per
       family and ARBITERED EMPIRICALLY: the unit arm computes one
       image-image block both ways (honest kernels and sign flip)
       before the algebra path is armed for that operator. Untested
       families default to the honest recompute of mechanism 2.
   Arithmetic caution, learned the hard way (2026-11-19):
   tau is a property of the operator as written, not of its physics
   family - T is antilinear, so the i of p = -i(nabla) is what makes
   the momentum time-odd; nabla itself is time-EVEN
   (tau = +1, user-confirmed 2026-11-19; the gradient family's
   relation is TT = +SS in single-half storage), NOT the -SS a
   first draft of this section claimed, borrowing the momentum's
   parity. The composite OT inherits the parent's tau:
   T(OT)T^{-1} = tau(O)(OT). The tau table is therefore per-operator
   and oracle-checked, never intuition-fed.
2. On-demand kernels: the cross blocks of bit-0-set operators - the
   fold content of section 2d - are irreducible, nothing stored
   determines them. They are computed when requested, by the honest
   kernels on the TimeReverse images (the TR flags of
   Transfer_psi/Transfer_derpsi). The cost equals the eager twin fill
   of 15.2, paid lazily, once per consumer request (cacheable by the
   caller within a consumer call).
3. Structural zeros: there are no other blocks - the XOR pairing
   annihilates them (no stored x image blocks for bit-0-clear
   operators, no stored x stored blocks for bit-0-set ones).

Placement: the retrieval contract lives in the GENERATOR MODULES -
block_matrix_module stays a plain data container (no stored procedure
components, section 5; no T-knowledge, section 2d), and the T-status
gate stays with the caller: only `$TR`-marked call sites may ask for
image-involving blocks, the standing marker policy. One accessor per
family is the suggested shape:

    ! Any block of the complete doubled-basis matrix of \nabla_mu:
    ! stored and algebraically reconstructible blocks served from the
    ! stored block_matrix, image-involving blocks materialised by the
    ! kernels on demand; the $TR call-site gate supplies the images.
    function nabla_block(mu, srow, scol, basis) result(A)

AMENDED 2026-12-08: the doubled-basis sector bookkeeping - the
stored-sector test, the doubled-basis sector count and the global index
of a doubled-basis state (the stored-k <-> image-k correspondence) -
is SHARED machinery of wavefunctions.f90, the owner of HFBlocks_global
and TimeReverse (sector_stored / sector_count / sector_image_index);
the per-family duplicates of the angular-momentum and gradient
accessors are gone. A family accessor builds on the shared helpers and
owns only its class table, its tau and its kernels.

Packaging note: for consumers contracting against stored-basis
quantities (rho_can, kappa_can over nwt), the natural packaging of
the cross blocks is the section 2d twin - the image columns relabelled
by their stored partners (the stored-k <-> image-k correspondence) -
so that the `$TR` consumer code keeps the shape of the legacy loops.
The five generators of 15.2 are then the EAGER materialisation of
what the accessor yields lazily (identical numbers, the legacy A/B
unchanged), and implementors may keep them behind it.
AMENDED 2026-11-20 (D-7, second round): the "may keep them behind it"
is decided - the twins stay BEHIND the accessor, not beside it as
public entry points: three honest generators plus one accessor per
family is the public interface (the 14.3 amendment of this date), the
fold requests served packaged as the named twins. Consumers under
the implicit design:

- zmomentum: stored-stored blocks of `\nabla_z` only - as today;
- `CompCOMCorrection` `$TR`: requests the fold content via the
  accessor, packaged as the twins, once per call - numerically
  identical to the eager design, with no family-wide doubled storage;
- `$NTR` consumers: the full basis already is the object; the
  accessor degenerates to the stored blocks.

AMENDED 2026-12-09 (D-5 resolution + consumer migration): the D-5
adjudication is settled by user statement - the fac/4 is the
canonical-occupation convention (rho_can carries the Kramers-pair
occupation) and the closing 2x is the doubled-basis contraction; no
fermionic-T pairing phase (DECISIONS.md D-5). The migration lands the
scenario-blind block-valued accessor `Nabla_half_bm` (the dense
`Nabla_half_fm` becomes its dense() wrapper, kept for the testing
arm's production-lane check) and rewrites the ph and `$TR` pp legs of
`CompCOMCorrection` as `contract` calls - the dense `nwt^2` loops and
the module-level `COM2_ph/pp_debug` scaffolding are deleted. The `$NTR`
mirrored pp leg stays dense (registry item 077). Gates: block unit net
green; HF and BCS A/B against the pre-step worktree binary
bit-identical in physical content (timers only); the committed golden
minimal reference is astropc19-keyed and not comparable on this
toolchain (the row-21 environmental token diff) - the A/B is the gate;
`$NTR` cranked-Mg24 HFB A/B not yet run (gate scenario
rebuilding parked with item 077).

What the implicit design buys over the five-generator eager one:
numerically nothing changes, the consumers keep their code shape; the
win is conceptual - three physical operators with one retrieval
contract instead of five named objects - and economical, no eager cost
for content nobody consumes. The doubled-basis oracle of 15.6 remains
the arbiter: the unit arm exercises the contract by requesting every
block of the complete matrix and judging it against the legacy
routine's honest half and fold - and, per mechanism 1, the tau table
by one image-image block per operator computed both ways.

Connection to the legacy bookkeeping (to be audited at migration
time, not assumed): CompCOMCorrection's `$TR` factors - fac/4 with
"rho_can is twice too large if T is conserved" and the doubling
"2 * COM2_*_debug" for "we summed over only half the states" - look
like the mechanism-1 algebra applied by hand inside the consumer: the
assumption that the omitted T-pairs' contributions mirror the summed
ones. The tau table makes those factors verifiable by the unit arm
instead of maintained as magic numbers; whether they are pure
T-pair mirroring or also carry the fermionic-T pairing phase is an
open empirical question for the migration's A/B.

AMENDED 2026-11-20 (D-7 resolution): the retrieval contract gains its
human-facing layer - two additions, both built on the section-3
metadata components (which supersede mechanism 1's "no block_matrix
component" policy above), neither changing a stored number:

1. Central doubled-basis contracts, implemented once instead of
   re-argued per family. First and immediate: the honest operator's
   trace over the T-doubled basis,

       Tr_full(O) = Tr_stored + tau * conj(Tr_stored) ,

   with the complex diagonal trace reconstructed from the stored half
   per sty - 2 Re, 2 i Im, or 0 by (tau, sty). The D-7 motivating
   statement ("is the physical trace twice the numerical one, or does
   it vanish by symmetry") becomes a one-call answer off the object;
   that it coincides with the honest full trace follows from
   mechanism 1b, and the arms assert it against the window below - a
   test assertion, never a re-derivation, per the standing rule.
   Validity gate follows the standing placement policy: the caller's
   `$TR` certainty (the stored basis IS the time-reversal half;
   goodqn bit 3 alone does not say the partner sectors are empty,
   the 2c mask-not-recoverable caveat). AMENDED later 2026-11-20
   (D-7, second round): the gate is now readable from the object
   itself - goodqn bit 4, the 2c amendment of this date; the `$TR`
   marker policy keeps governing production call sites, but the
   contracts and the unit arms read the scenario off the object and
   assert the doubling layer only in bit-4-set builds. The contract covers honest
   objects only (folded = .false.); composite-diagonal statements
   belong to mechanism-1 territory and stay D-5-GATED: the
   fold/mirror contraction contracts for double sums are NOT
   specified here and not before their mechanism is adjudicated.
2. The complete doubled-basis matrix as a one-call DEBUG WINDOW per
   family: every block of stored x stored, stored x image and
   image x image materialised EAGERLY (mechanisms 1-3 applied, the
   section-2d collapse visible as actual zeros), for human
   inspection and as the arms' full-box oracle - the angmom
   check_fullbox of 14.2b generalised from the opposite-half purity
   prints to the whole doubled basis; for the gradient family it IS
   the deferred 15.6 opposite-half adjudication, built rather than
   parked. Production consumers keep the lean accessor and its lazy
   packaging; the window never gates production, degenerates to the
   stored blocks in `$NTR` builds (the accessor's own degeneration),
   and stays `$TR`-gated, the standing marker policy.

The window is the arbiter of the trace contract and of every future
fold/mirror statement: the arms assert the central contracts against
the eagerly materialised truth; nothing in this layer is ever
re-derived by hand.

## 15.9 The D-7 implementation, sequenced (agreed 2026-11-20)

The sections above settle WHAT the doubled-basis layer is; the rows
below land it. No production consumer moves in these rows:
CompCOMCorrection keeps Nabla_half_fm, and calcJ2andBelyaev_HFB
(section 14.4 row 3) migrates only afterwards, consuming the accessor
and the trace contract. Gates follow the sprint's operational
workflow (block-matrix unit net, per-build unit arms, frozen `-O3`
compile, golden minimal).

| # | Commit | Contents | Gates |
|---|---|---|---|
| 1 | type layer | Hephaestos: `$GOODQN` bit 4 (preprocess.py, the symdic['T'] identity check, the bit-3 recipe). block_matrix_module: tau/folded components, TAU_EVEN/TAU_ODD constants, tau a mandatory init input (folded optional, default .false.); all in-repo init call sites pass it - multipoles T-even, the angmom honest trio T-odd, the gradient honest trio T-even, composites inherit. The honest-trace contract (doubled-basis trace from the stored half, goodqn bit 4 gated) as a public entry beside dense/print_dense | block-matrix unit net, contracts asserted on synthetic matrices; 4-config frozen mf compile; NLO golden minimal identical |
| 2 | interface collapse | the angular-momentum accessor in the get_nabla_block shape (14.3 amendment: any J-block of the complete matrix, fold content packaged as the named twin); Jt_spme_matrix and NablaT_spme_matrix demoted behind their accessors; arms assert accessor-packaged twins identical to the retired eager objects | unit arms green in every build; mf+fam compile; golden minimal identical |
| 3 | debug windows | the per-family complete-matrix window (eager doubled-basis materialisation, bit-4 gated, `$TR`-armed callers); arms assert the trace contract and every window block against the kernels - the angmom check_fullbox (14.2b) generalised to the doubled basis, and for the gradient family the window IS the parked 15.6 opposite-half adjudication (verdict and numbers recorded in 15.6 at landing) | arms green incl. NLO-TP compile; window-vs-kernel agreement at the oracle level; golden minimal identical |

Why the order:

- Bit 4 lands first, before any contract: the contracts and the arms of
  rows 1-3 read the scenario off the object; without the injected bit
  they could only guess from block counts - the 2c caveat says they must
  not. The standalone minimal init of block_matrix_module grows the
  matching defaults (contracts off unless the object carries bit 4;
  synthetic tests opt in explicitly).
- Row 2 demotes but keeps the numbers: the accessor serves the exact
  twin packaging, so the 14.4 row-3 consumer migration changes request
  shape, not arithmetic.
- D-1 and D-5 are untouched by these rows: the labelling overload stays
  a separate naming decision; D-5 is adjudicated when a contract needs
  the mirror mechanism, not before.

## 16. Pair and hole operators: the pair class (agreed in discussion 2026-12-12, not implemented)

The sprint's families so far represent one-body operators: maps on the
single-particle space, sesquilinear matrix elements, section 2a. The next
representation targets are the two-index pair objects of a Bogoliubov
calculation - the pairing tensors and fields, and their linear-response
(FAM) descendants - and the supermatrix that holds one of each. Agreed
with Wouter: they form ONE new class inside the existing type, extending
it exactly the way `lin` extended it for the antilinear composites (D-1,
section 2a amendment) - not a new storage type.

### 16.1 Selection rules: the word of a pair object

The pair tensor kappa_ij = <Phi| c_j c_i |Phi> of a signature-conserving
HFB state obeys

    kappa_ij = (q_i q_j)^* kappa_ij ,

so nonvanishing elements require q_i q_j = +1. The Rz charges are +/- i,
hence the pair couples OPPOSITE z-signatures (corrected by Wouter,
2026-12-12; the map intuition "the pair is sector diagonal" is
wrong for pair objects: q0**2 = -1 for q0 = +/- i). The contrast with the
one-body density - which pairs same-signature states, word 0, sector
diagonal - is the consistency check.

With parity and isospin the pair carries the PRODUCT of the
constituents' characters: same parity (bit 1 clear in
parity-conserving states), same isospin for the isoscalar pairing of
all current scenarios (bit 2 clear). The pairing word is therefore

    word(kappa, Delta) = 1

in every build of the tree, and the XOR machinery of section 2 applies
verbatim: at most 8 blocks, one per XOR pair {s, IEOR(s,1)} - the
signature pairs ConstructHFBHamil walks with its do B=1,8,2 loop. No
new selection-rule logic anywhere. For the general pair objects below
the word is NOT pinned: it is INHERITED from the source object (16.3).

### 16.2 Structure: exchange, fold, and what the kernel theorem fixes

Three structural facts hold for every member of the class,
independent of classification:

- Exchange antisymmetry: kappa_ij = -kappa_ji identically - a two-form,
  not a map. Over the stored basis this is exactly the existing kind
  machinery with kind = -1 across the XOR pairs; word-1 objects have no
  diagonal blocks, so diag and full_trace return structural zeros
  through the ordinary block list - no new contract.
- The honest object in a TR-conserving build is structurally zero (the
  -i sectors are empty; the odd-m multipole precedent), and the content
  lives in the fold kappa_iTj - pairs of a stored state with the
  T-image of a stored state, exactly the opposite signatures the
  word-1 rule demands. The fold is the section 2d/15.8 composite
  machinery verbatim; measured in the code: Delta_iTj = Delta_jTi, the
  symmetric fold of calcHFBgaps - word IEOR(1,1) = 0, kind +1 over the
  stored half.
- The kernel theorem (agreed 2026-12-12): the pairing kernel gbar of
  the tree's functionals is a spin-singlet isoscalar rotational scalar
  - T-, P- and Ry-even - hence STY_EVEN, and its matrix elements over
  STy-invariant pair states are real. The reality of kappa and Delta
  follows by the HFB chain (real h, real kernel -> real Delta -> real
  H -> real U, V -> real kappa), closed by the solver's real arithmetic
  - NOT by the section-2a argument, which degenerates to an identity
  for pair objects (bra and operator both transform; the sigma factors
  cancel). Hypotheses to record: singlet-isoscalar channel only; a
  triplet, isovector or tensor-coupled channel would derive its own
  character from its kernel when ever added.

Class table of the pp family, first member (ground-state kappa/Delta):

| entry | value | status |
|---|---|---|
| word | 1 honest / 0 folded | derived (16.1) |
| sty | STY_EVEN | kernel theorem (16.2) |
| herm | no input | the adjoint of a pair object is the opposite block of the HFB supermatrix: (Sum Delta_ij c+_i c+_j)^dagger = -Sum Delta*_ij c_i c_j - no adjoint class within the object |
| kind | -1 honest / +1 folded | derived from honest-vs-folded, never free |
| tau | TAU_ODD | SETTLED at implementation (16.7 row 2): the T-image content of the pair tensor obeys kappa_Tu,Tv = -conj(kappa_uv) - the fermionic T maps each annihilator of a stored state to minus the adjoint of its partner at the storage Kramers phases (T\|u_i> = \|u_Ti>, T\|u_Ti> = -\|u_i>) - so the master relation <Tu|O|Tv> = tau conj(<u|O|v>) fixes tau = -1. D-7 descriptive metadata for this family: the honest word-1 object has no diagonal blocks and full_trace refuses TR composites, so no fill logic or contract ever reads the sign; the family oracle pins the STORAGE structure (the fold's kind +1, the honest exchange) instead |
| diag | refused | in-block diagonal vanishes by exchange for every word |
| diagonal_only | refused | would store only a zero diagonal |

### 16.3 The general members: inherited classification

The ground-state kappa/Delta are the degenerate first members. QFAM
introduces two more, whose classification is INHERITED, not fixed:

- the pair images F20/F02 of an arbitrary perturbation (get_qpme_op's
  qp-space blocks, the 6a deferred legs): word, sty, tau inherited from
  the perturbation's own family table - the 2qp states |mn> carry
  IEOR(s_m, s_n) = word(F);
- the response pair objects (delta kappa, delta Delta): inherited the
  same way, the response chain being built entirely from STY_EVEN
  objects and therefore preserving the perturbation's characteristic
  (the section-2a consumer audit's reasoning).

The init signature therefore generalizes (16.4): word, sty, tau free
inputs; the pinned word = 1 was only the ground-state pairing.

Word-0 pair objects are IN SCOPE, not a corner: the FAM particle-number
and zcom perturbations (word 0 - the spurious-mode lane) induce
response forms with DIAGONAL blocks carrying in-block exchange
antisymmetry (kappa_ij = -kappa_ji within the sector, zero in-block
diagonal). init already stores such blocks; the fill contract gains
the in-block antisymmetry assertion (unit arm, debug window); diag is
refused for the species regardless of word.

The fold's (sty, tau) table: the fold relation
kappa_iTj = tau * conj(kappa_jTi) and the species' sty determine the
folded storage; one formula derived once for the class, pinned by the
family oracle per source family (the standing discipline; ground-state
evidence: the real symmetric fold). SETTLED at implementation (16.7
row 2): sty carried over from the honest object (STY_EVEN, the kernel
theorem - folding flips the word's z-bit only, the 2d rule), tau
inherited per the D-7 rule T(OT)T^-1 = tau(O)(OT), TAU_ODD from the
class table. The storage is the code's own fold convention verbatim:
the packaged numbers are the legacy $TR symmetric fold with its sign
(the calcHFBgaps mystery-sign line rides in the data, unresolved
deeper pairing questions stay parked there), and the oracle asserts
the packaged structure - fold symmetry, honest exchange, exact
gather - on the converged state.

Scope boundaries: Rz is conserved in every build of the tree, so
ground-state pair objects are word-1 only; a signature-BROKEN
many-body state (x-cranking) would add word-0 content to kappa - the
same boundary the one-body densities face, out of scope. The FAM
amplitudes themselves (X, Y, f_qpme) live in the qp basis and stay
dense; the pair objects served by the type are the sp-basis
representations. Their Bogoliubov images wait for the pair-mixing
successor of init_pair (6a amendment).

Provenance of the classification (agreed 2026-12-12): the classes are
init INPUTS in every case - the type derives nothing at runtime (the
section-1 contract: zero quantum-number logic at runtime) - and what
the FAM generalization changes is their PROVENANCE, not their
mechanism. The mf families carry the values in hardcoded family tables
(the D-7 pattern: design-time derivation, oracle-pinned constants in
the generator modules). The FAM members carry the values read off the
source object's stored components at the call site; the derivation
behind that flow is ONE inheritance theorem - the response chain is a
resolvent built from STY_EVEN, word-0 objects (h, Delta, real in the
STy basis, hence real U, V), and therefore preserves word, sty and tau
of the source - derived once, pinned by one oracle check (the
response's blocks visible against the source's word), after which the
transfer is mechanical. The herm slot follows the 16.4 table (refused
or omitted per member); the derived kind follows 16.6. The module
guards the inputs as today and never learns where they came from.

### 16.4 Type extension: the pair species, named by channel

One classification component, the lin precedent (D-1), named by the
user directive of 2026-12-12 (D-15) so the call site carries the
channel context:

    integer, parameter :: PARTICLE_HOLE     =  1  ! mixed indices: one
                                                  !  creation, one annihilation
    integer, parameter :: PARTICLE_PARTICLE = -1  ! both creation
                                                  !  (pair creation)
    integer, parameter :: HOLE_HOLE         = -1  ! both annihilation;
                                                  !  same species as
                                                  !  PARTICLE_PARTICLE

The structural content is unchanged: the ph operators have mixed
indices - one index a creation, the other an annihilation operator -
so the adjoint of a ph operator is again a ph operator, whence the
herm class within the object. The pair objects carry BOTH indices of
the same kind - both creation or both annihilation - over the doubled
particle-hole basis of the HFB problem: the adjoint maps
PARTICLE_PARTICLE to HOLE_HOLE (the opposite block of the HFB
supermatrix, its hole-side partner), and the index exchange becomes
an exact in-object relation. Strictly, kappa is an antisymmetric
two-index form and the folded Delta a symmetric one - the invariant
is the same-kind index structure, not the antisymmetry; the two
names document the leg kind, they do not create different objects.
Caveat recorded with D-15: the supermatrix's m22 slot (-h*) is
index-wise a PARTICLE_HOLE object (hole creation and hole
annihilation - mixed legs in the hole space); its hole-hole identity
is the slot's, not the species'.

- init: optional `channel`, default PARTICLE_HOLE. For the pair
  names (both = one species): herm is refused (must be absent), kind
  is derived (honest -1 / folded +1), word/sty/tau free;
  diagonal_only and ANTILINEAR combined with them are refused (the
  antilinear species has no pair meaning).
- diag: refuses pair objects (16.2 table).
- Runtime operations unbranched: block storage, the XOR pairing,
  fill_blocks, dense, rotate (C^T A C per block, unchanged for
  pair objects - both indices are covariant and the rotations are
  real), contract and full_trace all apply verbatim.
- Kind constants unchanged: KIND_SYMMETRIC/ANTISYMMETRIC gain a second
  producer, no new constants.

The herm input across the members (agreed 2026-12-12, the D-13 follow-up):
it follows the MEMBER, never the build - one init signature in every
executable, no $-marker gates the argument, and the module stays
marker-free. The markers keep doing only what they already do: gating
whether the FAM-only code regions where response members are constructed
exist at all. Three cases at the call site:

| member | herm | reason |
|---|---|---|
| static classified (h, F, the multipoles, the 2d composites) | required, as today | definite adjoint class, the 2a machinery |
| static pair objects (Delta, F20: PARTICLE_PARTICLE; kappa, F02: HOLE_HOLE) | refused | no adjoint class within the matrix (16.2); the kind is derived from honest-vs-folded |
| response members at omega != 0 (delta rho, X, Y) | omitted | no definite adjoint class at fixed omega: the adjoint is the member at -omega, the cross-omega relation delta rho(-omega) = delta rho(omega)^dagger being a contract between two members, not a class of one |

So in the mf executable every construction site passes herm (all objects
there are static and classified); in the fam executable the two species
coexist under the one signature - the static inputs pass it, the response
members omit it. The response members are stored as their (symmetric,
antisymmetric) parts, 16.6. A caller reading the source sees which species it
constructs from whether the argument is there.

A separate type was considered and rejected: it would duplicate block
storage, the XOR pairing, rotate, contract and dense - essentially the
whole module - and the supermatrix (16.5) would juggle two types where
one suffices.

### 16.5 The supermatrix

Bogoliubov calculations want the HFB supermatrix over (particles,
holes) - ConstructHFBHamil's arrangement,

    H = [[ h, Delta ], [ -Delta*, -h* ]]  (+ the caller's lambda shift),

per signature pair. Agreed shape (user aim): a thin composition type
holding one block_matrix of EACH class - one ph (h), one pp (Delta),
one hh - with shared n/goodqn guards, a dense() in the
ConstructHFBHamil layout, a supermatrix matvec apply for the GMRES consumers,
and one-call rotate of all constituents.

Two structural facts the composition rests on:

- the HFB supermatrix has only TWO independent constituents: the hh block
  is the hole mirror of ph (the hole of sector s lives at IEOR(s,1),
  entries -h* - trivial on the real stored halves) and H(2,1) = -Delta*;
  the section-15.8 mechanism-1 mirrors with the bit-0 complement and
  the fold's T-phase sign;
- the Bogoliubov images (calc_Q20's U^T O V* - V^T O^T U*, the qp
  conversions) are NOT rotations (6a) and stay consumer-side chains.

D-11 records the composition decision (three stored constituents vs
two plus mirrors); D-12 the lambda placement.

AMENDED 2026-12-12 (the concrete encoding, agreed in discussion): the
supermatrix is a thin composition type holding the TWO independent
constituents (the D-11 recommendation) plus shared bookkeeping:

    type :: hfb_matrix
      ! the two independent constituents, over the stored basis
      type(block_matrix) :: ph   ! h: MAP species, the ordinary one-body object
      type(block_matrix) :: pp   ! the pair block: PAIR species; the folded
                                 !  composite (word 0, kind +1) while goodqn
                                 !  bit 4 is set, the honest form otherwise
      ! shared bookkeeping, guarded at init
      integer            :: n      ! stored basis size, sum HFBlocks
      integer            :: goodqn ! the injected mask, verbatim
    contains
      procedure :: init    ! consistency guards only (below)
      procedure :: dense   ! the ConstructHFBHamil arrangement, per superblock
      procedure :: apply   ! the supermatrix matvec on (X, Y) amplitude pairs
      procedure :: rotate  ! one sym_rotation, delegated to both constituents
    end type

Encoding decisions:

- The hole side is NOT stored and carries NO new sector encoding: the
  hole of a stored state is its T-image - on the doubled basis the
  bit-0 complement (16.2), which while goodqn bit 4 is set degenerates
  to the Kramers copy of the stored sectors. Both hole mirrors (the hh
  block -h* and the lower -Delta*) are the section-15.8 mechanism-1
  mirrors of the stored constituents: contracts, served on demand,
  materialized eagerly only in the debug window (the D-7 pattern).
  The D-11 option B (three stored constituents + a mirror-consistency
  guard) is the alternative; dense() must assemble bit-identically to
  ConstructHFBHamil in either shape.
- No doubled index-space component exists: the doubled space is the
  stored basis x {particle, hole}, laid out per superblock exactly as
  ConstructHFBHamil lays it out. The st bounds and the per-isospin
  signature-pair structure are shared with the constituents (same
  HFBlocks), so init guards nothing but consistency: equal n, equal st
  bounds, equal goodqn, and the pp object's word consistent with the
  pairing family (16.1/16.3).
- The lambda shifts stay caller-side (the D-12 recommendation): the
  type holds h as computed; the eigenproblem's shift is the caller's
  subtraction, as ConstructHFBHamil's callers do today.
- apply: the matvec on an (X, Y) amplitude pair - the four block
  products with the mirrors' sign bookkeeping; the omega (and lambda)
  shifts stay in the caller, the FAM resolvent being (H - omega)
  there. The Bogoliubov images (16.3 scope note) are not part of the
  type.
- rotate: delegates to the constituents' own rotate - one call, two
  block rotations, no new arithmetic.

Considered and rejected: making the supermatrix itself a block_matrix
over the doubled basis (a fourth sector bit for particle-vs-hole, the
XOR machinery serving the Nambu blocks uniformly). Leaner-looking,
but: the doubled basis is not a basis of stored states (the holes are
T-images - no fill callbacks exist for them, the mirrors are
derivable, not fillable), and the sector words would fork module-wide
(4-bit words, 6-bit masks, every landed family and the Hephaestos
injection touched) for zero consumer gain. The composition type costs
five bookkeeping lines and changes nothing in block_matrix_module.

AMENDED 2026-12-12 (second amendment, Wouter: the FAM supermatrix):
the static two-constituent shape above is the SPECIAL CASE. In the
FAM the supermatrix acting on the amplitude pair (X, Y) has FOUR
blocks that are independent objects - the (2,2) block is not the
conjugate of the (1,2) pair block, nor (2,1) of (1,1): the response
channels carry four independently classified members. The type
therefore holds four slots,

    type :: hfb_matrix
      type(block_matrix) :: m11  ! ph -> ph: PARTICLE_HOLE (h, or the
                                 !  ph-ph response block)
      type(block_matrix) :: m12  ! pp -> ph: PARTICLE_PARTICLE (Delta, or
                                 !  the pairing response coupling)
      type(block_matrix) :: m21  ! ph -> pp: HOLE_HOLE (-Delta*, or its
                                 !  response analogue)
      type(block_matrix) :: m22  ! pp -> pp: PARTICLE_HOLE (-h*, or the
                                 !  pp-pp response block) - mixed legs
                                 !  in the hole space; the hole-hole
                                 !  identity is the slot's, not the
                                 !  species'
      integer :: n, goodqn
      logical :: static_mode     ! .true. = m21/m22 are the D-11 mirrors
                                 !  of m12/m11, derived on demand
    contains
      procedure :: init_static   ! two constituents, mirrors derived (D-11)
      procedure :: init_general  ! four independent constituents (FAM)
      procedure :: dense, apply, rotate
    end type

The mirror relations become an init MODE, not a structural assumption:
the static HFB supermatrix is static_mode = .true. (two stored + the
15.8 mirror contracts, exactly the D-11 shape), the FAM supermatrix
the general case with four independently classified members (their
classification inherited per 16.3; the species per slot is fixed by
the slot's index structure). The runtime operations are mode-blind -
they see four block_matrix objects either way.

AMENDED 2026-12-12 (third point, Wouter: the Bogoliubov
transformations): the FAM solvers need the amplitude-basis changes
applied around the supermatrix - the ordinary Bogoliubov
transformation (sp amplitudes to qp amplitudes) and its inverse on
(X, Y) pairs, and the similarity transform of the supermatrix itself.
These are NOT rotations (6a): the amplitude transformation mixes the
X and Y members with conjugations (the (U, V) structure of the
doubled basis), so it needs its own carrier - the pair-mixing
successor of init_pair, promoted from deferred to designed. The
carrier owns the transforms (both directions, on amplitude pairs);
the qp-space application of the supermatrix composes them:

    x_qp -> (inverse) -> apply(H_sp) -> (ordinary) -> x_qp

AMENDED 2026-12-12 (the carrier sketch, the four shape points agreed;
eager-vs-lazy extraction the remaining open item, D-14):

    type :: bogo_block
      real(8), allocatable :: U(:, :), V(:, :)  ! (T, T) per superblock
    end type

    type :: bogo_transformation
      integer :: n, st(0:8)        ! sector bounds, shared with the
                                   !  supermatrix's constituents
      type(bogo_block) :: blk(4)   ! the (isospin, signature-pair)
                                   !  superblocks B = 1, 3, 5, 7
    contains
      procedure :: init_from_dense ! extract + the structure checks
      procedure :: to_qp           ! ordinary: amplitude quarters sp -> qp
      procedure :: to_sp           ! inverted: qp -> sp
    end type

- Real throughout (bogo is real(8); the amplitude transforms' conjugations
  become sign flips on the Im quarters - real block products plus sign
  patterns, no complex arithmetic anywhere, the D-13 quarters idiom). The
  exact sign patterns follow the transform_sp_to_qp reference convention,
  oracle-checked, never stated from memory here.
- init_from_dense: the sym_rotation precedent - per superblock, the U and
  V blocks extracted from the dense 2nwt x 2nwt array, off-superblock
  vanishing and the Bogoliubov identities (U Ut + V Vt = I per block)
  checked loud, once.
- to_qp / to_sp are carrier members (they need the U, V internals); the
  supermatrix similarity transform is composed at the caller - apply
  sandwiched between the inverse and the ordinary transform - not a member.
- The $TR reduced shape (Kramers degeneracy, the reduced bogo columns)
  rides goodqn bit 4 via the shared sector-image bookkeeping of
  wavefunctions.f90, like the mirrors.

Reference convention: the dense bogo array (2nwt x 2nwt, the (u, v)
columns).

LANDING RECORD, design 16.7 row 3 (2026-12-13): the static
supermatrix is implemented as the `hfb_matrix` type of
block_matrix_module - the four slots and the static_mode flag of this
section, with `init_static` storing m11/m12 and serving m21/m22 by the
mirror contracts (nothing is stored on the hole side); `dense()`
assembles the ConstructHFBHamil arrangement bit-identically (the unit
arm judges it against the legacy arithmetic on all seven reference
HFBlocks patterns, honest and fold, and the A/B against the legacy
`ConstructHFBHamil` call was bit-exact on the production HFB scenarios
before the legacy call sites were migrated); `apply` is the supermatrix
matvec in the dense() layout - the (X, Y) amplitude-pair layout of the
FAM consumers is a row-4/5 question; `rotate` delegates. The lambda
retirement of D-12 landed in obtain_eqp; the direct/gradient solvers
keep their per-trial shifts (the secant search changes lambda per
iteration), the type staying operator-pure.

One measured property of the legacy layout, recorded here because the
supermatrix inherits it: the pairing slots are self-consistent only
for N2 = 0 (the stored-half superblocks of the T-conserving builds)
or N = N2; when a pair skips its first sector (N = 0, N2 > 0) or the
two-sided pair is not square, ConstructHFBHamil's slot expressions
read across the sector boundaries of the storage arrays. No basis of
the tree produces such shapes (T-broken builds store full Kramers
pairs, so N = N2 whenever both sectors are populated), and
`init_static`/`apply` refuse the unaligned shapes where the
arithmetic is not defined; the dense() expansion of the type
reproduces the legacy numbers exactly on the aligned shapes.

### 16.6 Complex entries in the FAM context (D-13)

CORRECTED 2026-12-12, twice, by Wouter's delta-rho work: the halves that
classify the response members are the SYMMETRIC and ANTISYMMETRIC parts,
not (re, im). The symmetric part is omega-even and the antisymmetric part
omega-odd (delta rho(omega)^T = delta rho(-omega)^* makes the transposed
conjugate the member at -omega), so the pair is the classifiable
decomposition:

    every member of the type is stored as its (symmetric, antisymmetric)
    pair, each part classifiable with kind = +/-1 and the CONJ-FREE
    partner relation A(s',s) = kind * A(s,s')^T - the one-block-per-XOR-
    pair economy and every partner-reading routine transfer verbatim to
    complex storage, and no third kind value exists.

    The omega parities are a CONSEQUENCE of this, not a classification
    datum - nothing encodes them: the reflection

        delta(-omega) = delta(omega)^dagger

    holds identically (the density operator is hermitian in time, in
    every build, no tau input), and with the transpose structures it
    makes the REAL half of the symmetric part omega-even and the real
    half of the antisymmetric part omega-odd (delta_S(-omega) =
    delta_S(omega)*, delta_A(-omega) = -delta_A(omega)*). The -omega
    members are never stored; they are the adjoints of the stored ones,
    reconstructed by the same partner machinery. The source's tau
    enters only the fold bookkeeping of 16.3, never the omega
    structure.

For the static members the pair degenerates to the section-12 (re, im)
halves with the 2a reality classes (a hermitian operator: Re symmetric,
Im antisymmetric) - the omega = 0 case of the same statement. For the
response members both parts are present and complex: no reality class on
either part, but the full classification - word, partner relations,
omega parity - rides along, and herm stays refused/omitted per the 16.4
table (the parts' kind relations are transpose statements, not adjoint
classes).

The complex fork (D-13) changes exactly one thing: the DECLARATION -
complex(8) in FAM builds per the vectors.f90 COULOMB_COMPLEX precedent,
typing not contracts.

### 16.7 Sequencing (rows, one commit each; gates per the operational workflow)

| # | Contents | Gates |
|---|---|---|
| 1 | The pair species (PARTICLE_PARTICLE / HOLE_HOLE names): init branch (derived kind, herm refusal), diag refusal, word-0 diagonal-block fill contract + in-block antisymmetry assertion; unit net + refusal scenarios extended | block unit net; 4-config frozen mf compile; golden minimal |
| 2 | The pairing family: class table with tau settled (oracle), honest/folded kappa/Delta producers beside calcHFBgaps' conventions | family oracle; A/B vs parked binaries (HF + $TR HFB) |
| 3 | The supermatrix: composition per D-11, lambda per D-12, dense() in the ConstructHFBHamil layout; first consumer gate ConstructHFBHamil fed from the block objects | A/B bit-identical H assembly, HF and $TR HFB |
| 4 | FAM pair images F20/F02 (inherited classification) behind the existing transform_sp_to_qp lanes; qp phase deferred (6a) | fam unit tests; A/B vs parked fam anchor |
| 5 | The Bogoliubov-transformation carrier (D-14): amplitude transforms both directions on (X, Y) pairs, the supermatrix similarity transform; the pair-mixing successor of init_pair | family oracle vs the dense bogo chains (transform_sp_to_qp, calc_Q20); fam unit tests |

### 16.8 Initialization example (agreed 2026-12-12; illustrative, not yet compilable)

The density response to Q20 at the solver's frequency, in the house
form of the init call (positional HFBlocks/symmetry/herm/sty/tau,
keywords after) - making the 16.3 provenance flow, the 16.4 herm
table and the 16.6 (S, A) pair concrete:

    !-------------------------------------------------------------------
    ! The drive: a static classified MAP object, exactly as today.
    !-------------------------------------------------------------------
    call F%init(HFBlocks_global, word_Q20, HERMITIAN, STY_EVEN, TAU_EVEN, &
    &           goodqn=goodqn)
    call F%fill_blocks(fill_Qlm_matrix, Q20_params)

    !-------------------------------------------------------------------
    ! The response: the drive's metadata flows through verbatim (16.3);
    ! herm is OMITTED - no adjoint class at fixed omega (16.4) - and the
    ! kind input returns, selecting the half of the (symmetric,
    ! antisymmetric) pair (16.6). In FAM builds the storage declaration
    ! is complex(8) (16.6, D-13); the -omega member is never stored -
    ! it is the adjoint of the stored one.
    !-------------------------------------------------------------------
    call drho_sym%init(HFBlocks_global, F%symmetry, F%sty, F%tau,         &
    &                  goodqn=goodqn, kind=KIND_SYMMETRIC)
    call drho_antisym%init(HFBlocks_global, F%symmetry, F%sty, F%tau,     &
    &                  goodqn=goodqn, kind=KIND_ANTISYMMETRIC)
    call drho_sym%fill_blocks(fill_drho_sym, QRPA_params)
    call drho_antisym%fill_blocks(fill_drho_antisym, QRPA_params)

    !-------------------------------------------------------------------
    ! The pairing-tensor response delta kappa: both indices annihilation,
    ! so it constructs as HOLE_HOLE; the pairing-field response delta
    ! Delta would construct PARTICLE_PARTICLE - same species, same object
    ! shape. herm refused outright (16.2); the kind is derived from
    ! honest-vs-folded (16.4).
    !-------------------------------------------------------------------
    call dkappa%init(HFBlocks_global, F%symmetry, F%sty, F%tau,           &
    &                goodqn=goodqn, channel=HOLE_HOLE)

What the example makes visible: the provenance is the drive object's
stored components - nobody hardcodes or derives anything at this call
site, and a T-odd drive works through the same lines with its own
components (the response code is drive-agnostic); kind carries ONE
meaning across the whole type, the transpose relation of the stored
numbers A(s',s) = kind * A(s,s')^T, conj-free, valid on complex
storage verbatim, with a producer per member (herm*sty for static
maps, honest-vs-folded for pair objects, the part selector for the
response members - which is why it reappears as an input exactly when
herm disappears); and no markers appear - the init signature is
identical in mf and FAM executables, the build-dependence being the
declaration fork of sym_block%A and the ordinary $FAM gating of
whether this code exists at all.
