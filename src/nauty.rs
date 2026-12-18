/// From nauty.h:
///
/// *   Conventions and Assumptions:                                             *
/// *                                                                            *
/// *    A 'setword' is the chunk of memory that is occupied by one part of      *
/// *    a set.  This is assumed to be >= WORDSIZE bits in size.                 *
/// *                                                                            *
/// *    The rightmost (loworder) WORDSIZE bits of setwords are numbered         *
/// *    0..WORDSIZE-1, left to right.  It is necessary that the 2^WORDSIZE      *
/// *    setwords with the other bits zero are totally ordered under <,=,>.      *
/// *    This needs care on a 1's-complement machine.                            *
/// *                                                                            *
/// *    The int variables m and n have consistent meanings throughout.          *
/// *    Graphs have n vertices always, and sets have m setwords always.         *
/// *                                                                            *
/// *    A 'set' consists of m contiguous setwords, whose bits are numbered      *
/// *    0,1,2,... from left (high-order) to right (low-order), using only       *
/// *    the rightmost WORDSIZE bits of each setword.  It is used to             *
/// *    represent a subset of {0,1,...,n-1} in the usual way - bit number x     *
/// *    is 1 iff x is in the subset.  Bits numbered n or greater, and           *
/// *    unnumbered bits, are assumed permanently zero.                          *
/// *                                                                            *
/// *    A 'graph' consists of n contiguous sets.  The i-th set represents       *
/// *    the vertices adjacent to vertex i, for i = 0,1,...,n-1.                 *
/// *                                                                            *
/// *    A 'permutation' is an array of n ints repesenting a permutation of      *
/// *    the set {0,1,...,n-1}.  The value of the i-th entry is the number to    *
/// *    which i is mapped.                                                      *
/// *                                                                            *
/// *    If g is a graph and p is a permutation, then g^p is the graph in        *
/// *    which vertex i is adjacent to vertex j iff vertex p[i] is adjacent      *
/// *    to vertex p[j] in g.                                                    *
/// *                                                                            *
/// *    A partition nest is represented by a pair (lab,ptn), where lab and ptn  *
/// *    are int arrays.  The "partition at level x" is the partition whose      *
/// *    cells are {lab[i],lab[i+1],...,lab[j]}, where [i,j] is a maximal        *
/// *    subinterval of [0,n-1] such that ptn[k] > x for i <= k < j and          *
/// *    ptn[j] <= x.  The partition at level 0 is given to nauty by the user.   *
/// *    This is  refined for the root of the tree, which has level 1.           *
///
/// here WORDSIZE == size_of(usize)
use crate::{
    graph6::BIT,
    gtools::{
        g6char::G6Char,
        g6error::G6Error,
        g6string::{G6String, graph_size},
    },
    level_data::LevelData,
    naugraph::isautom,
    nautil::{doref_nest, fmperm, maketargetcell, maketargetcell_mut, orbjoin, writeperm},
    nauty::partition_nest::{
        PartitionNest,
        partition::{Partition, cell::Cell},
    },
};
use bitvec::{bitvec, order::Msb0, vec::BitVec, view::BitView};
use std::{
    cell::RefCell,
    fmt::Debug,
    fs::File,
    io::Read,
    mem,
    ops::{Index, IndexMut, Range},
    rc::Rc,
    todo, vec,
};

pub mod active;
pub mod partition_nest;
#[cfg(test)]
pub mod test;

pub trait UserAutomProc {
    fn userautomproc(
        &mut self,
        count: usize,
        p: &[usize],
        _orbits: &[usize],
        _numorbits: usize,
        _stabvertex: usize,
        n: usize,
    );
}

#[derive(Default)]
pub struct OptionBlk<'a> {
    pub getcanon: u8,                   /* make canong and canonlab? */
    pub digraph: bool,                  /* multiple edges or loops? */
    pub writeautoms: bool,              /* write automorphisms? */
    pub writemarkers: bool,             /* write stats on pts fixed, etc.? */
    pub defaultptn: bool,               /* set lab,ptn,active for single cell? */
    pub cartesian: bool,                /* use cartesian rep for writing automs? */
    pub linelength: Option<usize>,      /* max chars/line (excl. '\n') for output */
    pub outfile: Option<RefCell<File>>, /* file for output, if any */
    pub usernodeproc: Option<()>,
    /* procedure called for each automorphism */
    pub userautomproc: Option<&'a mut dyn UserAutomProc>,
    pub userlevelproc: Option<()>, /* procedure called for each level */
    pub usercanonproc: Option<()>, /* procedure called for better labellings */
    pub tc_level: usize,           /* max level for smart target cell choosing */
    pub mininvarlevel: u8,         /* min level for invariant computation */
    pub maxinvarlevel: u8,         /* max level for invariant computation */
    pub invararg: u8,              /* value passed to (*invarproc)() */
    pub schreier: bool,            /* use random schreier method */  // skip for now
}

impl OptionBlk<'_> {
    fn userautomproc(
        &mut self,
        count: usize,
        p: &[usize],
        orbits: &[usize],
        numorbits: usize,
        stabvertex: usize,
        n: usize,
    ) {
        self.userautomproc
            .as_mut()
            .map(|t| t.userautomproc(count, p, orbits, numorbits, stabvertex, n));
    }
}

pub struct StatBlk {
    pub grpsize1: f64, /* size of group is grpsize1 * 10^grpsize2 */
    pub grpsize2: i64,
    pub numorbits: usize,     /* number of orbits in group */
    pub numgenerators: usize, /* number of generators found */
    pub errstatus: u8,        /* if non-zero : an error code */
    pub numnodes: usize,      /* total number of nodes */
    pub numbadleaves: usize,  /* number of leaves of no use */
    pub maxlevel: usize,      /* maximum depth of search */
    pub tctotal: usize,       /* total size of all target cells */
    pub canupdates: usize,    /* number of updates of best label */
    pub invapplics: usize,    /* number of applications of invarproc */
    pub invsuccesses: usize,  /* number of successful uses of invarproc() */
    pub invarsuclevel: usize, /* least level where invarproc worked */
}

impl StatBlk {
    fn new(numorbits: usize) -> Self {
        Self {
            numorbits,
            ..Default::default()
        }
    }

    fn multiply_grpsize(&mut self, i: f64) {
        self.grpsize1 *= i;
        if self.grpsize1 > 1.0e10 {
            self.grpsize1 /= 1.0e10;
            self.grpsize2 = 10;
        }
    }
}

impl Default for StatBlk {
    fn default() -> Self {
        Self {
            grpsize1: 1.0,
            grpsize2: 0,
            numorbits: 0,
            numgenerators: 0,
            errstatus: 0,
            numnodes: 0,
            numbadleaves: 0,
            maxlevel: 0,
            tctotal: 0,
            canupdates: 0,
            invapplics: 0,
            invsuccesses: 0,
            invarsuclevel: 0,
        }
    }
}

pub const WORDSIZE: usize = usize::BITS as usize;
const LOG_WORDSIZE: u8 = (WORDSIZE - 1).count_ones() as u8;
pub const NAUTY_INFINITY: usize = 2_000_000_002; /* Max graph size is 2 billion */
pub const NAUTY_INFINITY_I: isize = 2_000_000_002; /* Max graph size is 2 billion */

// the BitVec of index i has the vertices adjascent to vertex of index i.
// g.0[i][j] == 1 iff (i, j) is an edge of g.
pub type Set = BitVec<usize, Msb0>;
pub mod graph;
pub type NautyCounter = u128;

pub trait SetTrait: Sized {
    fn difference(&self, other: &Self) -> Self;
    fn first_bit_nz_index(&self) -> usize;
    fn zeros(n: usize) -> Self;
    fn ones(n: usize) -> Self;
    fn one(n: usize, index: usize) -> Self;
    fn from_sym_usize(x: usize, size: usize) -> Self;
    fn add_one(&mut self, index: usize);
    fn remove_one(&mut self, index: usize);
    fn except_one(&self, index: usize) -> Self;
    fn filter(&self, other: &Self) -> Self;
    fn ones_iter(&self) -> SetIterator;
    fn rounding_ones_iter(&self, hint: usize) -> RoundingSetIterator;
    fn bit_mask_from(&self, pos: usize) -> Self;
    fn bit_mask(&self, range: Range<usize>) -> Self;
    fn masked_from(&self, pos: usize) -> Self;
    fn masked(&self, range: Range<usize>) -> Self;
    fn permset(&self, perm: &[usize]) -> Self;
    fn takebit(&mut self) -> usize;
    fn is_zero(&self) -> bool;
    fn shortprune(&mut self, set2: &Self);
    fn longprune(self, fix: &Self, fms: &[Self]) -> Self;
    fn xnextbit(&self) -> usize;
}

impl SetTrait for Set {
    fn difference(&self, other: &Self) -> Self {
        self.clone() & !other.clone()
    }

    fn add_one(&mut self, index: usize) {
        self.set(index, true);
    }

    fn remove_one(&mut self, index: usize) {
        self.set(index, false);
    }

    fn except_one(&self, index: usize) -> Self {
        let mut s = self.clone();
        s.set(index, false);
        s
    }

    fn first_bit_nz_index(&self) -> usize {
        self.leading_zeros()
    }

    fn zeros(n: usize) -> Self {
        bitvec![usize, Msb0; 0; n]
    }

    fn ones(n: usize) -> Self {
        bitvec![usize, Msb0; 1; n]
    }

    fn one(n: usize, index: usize) -> Self {
        let mut s = Self::zeros(n);
        s.set(index, true);
        s
    }

    fn from_sym_usize(x: usize, size: usize) -> Self {
        let mut v = x.view_bits::<Msb0>().to_bitvec();
        v.reverse();
        v.truncate(size);
        v
    }

    fn filter(&self, other: &Self) -> Self {
        self.clone() & other
    }

    fn ones_iter(&self) -> SetIterator {
        SetIterator { set: self.clone() }
    }

    fn rounding_ones_iter(&self, hint: usize) -> RoundingSetIterator {
        RoundingSetIterator {
            set: self.clone(),
            current_index: hint,
        }
    }

    fn bit_mask_from(&self, pos: usize) -> Self {
        let mut result = bitvec![usize, Msb0; 0; pos];
        result.extend_from_bitslice(self[0..self.len() - pos].iter().as_bitslice());
        result
    }

    fn masked_from(&self, pos: usize) -> Self {
        self.filter(&self.bit_mask_from(pos))
    }

    fn bit_mask(&self, range: Range<usize>) -> Self {
        let mut result = bitvec![usize, Msb0; 0; range.start];
        result.extend_from_bitslice(self[range.clone()].iter().as_bitslice());
        result.extend_from_bitslice(&bitvec![usize, Msb0; 0; self.len() - range.end]);
        result
    }

    fn masked(&self, range: Range<usize>) -> Self {
        self.filter(&self.bit_mask(range))
    }

    /*****************************************************************************
     *                                                                            *
     *  permset(set1,set2,m,perm)  defines set2 to be the set                     *
     *  {perm[i] | i in set1}.                                                    *
     *                                                                            *
     *  GLOBALS ACCESSED: bit<r>,leftbit<r>                                       *
     *                                                                            *
     *****************************************************************************/
    // nautil.c 154
    fn permset(&self, perm: &[usize]) -> Self {
        let mut setw = self.clone();
        let mut set2 = Self::zeros(self.len());
        while !setw.is_zero() {
            let b = setw.takebit();
            set2.set(perm[b], true);
        }
        set2
    }

    fn takebit(&mut self) -> usize {
        let iw = self.first_bit_nz_index();
        self.set(iw, false);
        iw
    }

    fn is_zero(&self) -> bool {
        self.first_one().is_none()
    }

    fn shortprune(&mut self, set2: &Self) {
        *self = self.clone() & set2;
    }

    /*****************************************************************************
     *                                                                            *
     *  longprune(tcell,fix,bottom,top,m) removes zero or elements of the set     *
     *  tcell.  It is assumed that addresses bottom through top-1 contain         *
     *  contiguous pairs of sets (f1,m1),(f2,m2), ... .  tcell is intersected     *
     *  with each mi such that fi is a subset of fix.                             *
     *                                                                            *
     *  GLOBALS ACCESSED: NONE                                                    *
     *                                                                            *
     *****************************************************************************/
    // nautil.c 647

    fn longprune(mut self, fix: &Self, fms: &[Self]) -> Self {
        for fm in fms.chunks_exact(2) {
            if let [f, m] = fm {
                if (fix.clone() & (!f.clone())).any() {
                    self &= m;
                }
            }
        }
        self
    }

    fn xnextbit(&self) -> usize {
        self.len() - 1 - self.first_bit_nz_index()
    }
}

impl<'a, 'b> From<&'a Cell<'b>> for Set {
    fn from(value: &'a Cell) -> Self {
        let mut set = Self::zeros(value.partition.len());
        for i in value.iter() {
            set.set(*i, true);
        }
        set
    }
}

pub struct RoundingSetIterator {
    set: Set,
    current_index: usize,
}

impl Iterator for RoundingSetIterator {
    type Item = usize;

    fn next(&mut self) -> Option<Self::Item> {
        let setwd: Set = self.set.bit_mask_from(self.current_index);
        let mut lz = setwd.leading_zeros();
        if lz == setwd.len() {
            lz = self.set.leading_zeros();
        }
        if lz == self.set.len() {
            return None;
        }
        self.current_index = (lz + 1) % self.set.len();
        Some(lz)
    }
}

pub struct SetIterator {
    set: Set,
}

impl Iterator for SetIterator {
    type Item = usize;

    fn next(&mut self) -> Option<Self::Item> {
        let lz = self.set.leading_zeros();
        if lz == self.set.len() {
            None
        } else {
            self.set.remove_one(lz);
            Some(lz)
        }
    }
}

impl IndexMut<usize> for graph::Graph {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.0[index]
    }
}

impl Index<usize> for graph::Graph {
    type Output = Set;

    fn index(&self, index: usize) -> &Self::Output {
        &self.0[index]
    }
}

fn bitvec_from_f(n: usize, i: usize, f: fn(usize, usize, usize) -> bool) -> BitVec<usize, Msb0> {
    let mut result: BitVec<usize, Msb0> = bitvec![usize, Msb0; 0; n];
    for i_other_vertex in 0..n {
        if i_other_vertex == i {
            assert!(
                !f(i, i_other_vertex, n),
                "function given to from_f must not be true for i == i_other_vertex"
            )
        }
        result.set(i_other_vertex, f(i, i_other_vertex, n));
    }
    result
}

fn bitvec_from_closure<F: Fn(usize, usize, usize) -> bool + Copy>(
    n: usize,
    i: usize,
    f: F,
) -> BitVec<usize, Msb0> {
    let mut result: BitVec<usize, Msb0> = bitvec![usize, Msb0; 0; n];
    for i_other_vertex in 0..n {
        if i_other_vertex == i {
            assert!(
                !f(i, i_other_vertex, n),
                "closure given to from_closure must not be true for i == i_other_vertex"
            )
        }
        result.set(i_other_vertex, f(i, i_other_vertex, n));
    }
    result
}

pub fn u32_to_bitvec(u: u32, n: usize) -> BitVec<usize, Msb0> {
    let mut bv: BitVec<usize, Msb0> = bitvec![usize, Msb0;];
    bv.extend_from_bitslice(u.view_bits::<Msb0>().split_at(n).0);
    bv
}

/// a dynamic associative array usize -> usize based on Vec rather than HashMap or BTreeMap
struct VecMap(Vec<Option<usize>>);

impl VecMap {
    pub fn new() -> Self {
        Self(vec![])
    }

    pub fn get(&self, index: usize) -> usize {
        self.get_safely(index).unwrap()
    }

    pub fn get_safely(&self, index: usize) -> Option<usize> {
        if index >= self.0.len() {
            None
        } else {
            self.0[index]
        }
    }

    pub fn set(&mut self, index: usize, value: usize) {
        while self.0.len() < index + 1 {
            self.0.push(None);
        }
        self.0[index] = Some(value);
    }

    pub fn increment(&mut self, index: usize) {
        if let Some(v) = &mut self.0[index] {
            *v += 1;
        }
    }
}

// static variables in nauty.c
#[derive(Default)]
pub struct NautyEnv {
    pub labelorg: usize,
    /* local versions of some of the arguments: */
    pub orbits: Vec<usize>,
    /* temporary versions of some stats: */
    pub invapplics: usize,
    pub invsuccesses: usize,
    pub invarsuclevel: usize,
    /* working variables: <the "bsf leaf" is the leaf which is best guess so far at the canonical leaf>  */
    pub gca_first: usize, /* level of greatest common ancestor of current node and first leaf */
    pub gca_canon: usize, /* ditto for current node and bsf leaf */
    pub noncheaplevel: usize, /* level of greatest ancestor for which cheapautom==FALSE */
    pub allsamelevel: usize, /* level of least ancestor of first leaf for which all descendant leaves are known to be equivalent */
    pub eqlev_first: usize,  /* level to which codes for this node match those for first leaf */
    pub eqlev_canon: isize,  /* level to which codes for this node match those for the bsf leaf. */
    pub comp_canon: isize, /* -1,0,1 according as code at eqlev_canon+1 is <,==,> that for bsf leaf.  Also used for similar purpose during leaf processing */
    pub samerows: usize, /* number of rows of canong which are correct for the bsf leaf  BDM:correct description? */
    pub canonlevel: usize, /* level of bsf leaf */
    pub stabvertex: usize, /* point fixed in ancestor of first leaf at level gca_canon */
    pub cosetindex: usize, /* the point being fixed at level gca_first */
    pub needshortprune: bool, /* used to flag calls to shortprune */

    pub workperm: Vec<usize>,
    pub fixedpts: Set,
    pub first_partition: Partition,
    pub canon_partition: Partition,
    pub firstcode: Vec<u16>,
    pub canoncode: Vec<u16>,
    pub firsttc: Vec<isize>,
    pub active: Vec<Set>,
    pub workspace: Vec<Set>, /*work area to hold automorphism data */
    pub fmptr_index: usize,  /* pointer into workspace */
}

impl NautyEnv {
    fn new(n: usize) -> Self {
        Self {
            firstcode: vec![0; n + 2],
            firsttc: vec![0; n + 2],
            canoncode: vec![0; n + 2],
            workspace: vec![bitvec![usize, Msb0; 0; n]; 50],
            ..Default::default()
        }
    }

    fn recover(&mut self, getcanon: u8, level: usize) {
        if level < self.noncheaplevel {
            self.noncheaplevel = level + 1;
        }
        if level < self.eqlev_first {
            self.eqlev_first = level;
        }
        if getcanon != 0 {
            if level < self.gca_canon {
                self.gca_canon = level;
            }
            if level as isize <= self.eqlev_canon {
                self.eqlev_canon = level as isize;
                self.comp_canon = 0;
            }
        }
    }
}
/*****************************************************************************
*                                                                            *
*  This procedure finds generators for the automorphism group of a           *
*  vertex-coloured graph and optionally finds a canonically labelled         *
*  isomorph.  A description of the data structures can be found in           *
*  nauty.h and in the "nauty User's Guide".  The Guide also gives            *
*  many more details about its use, and implementation notes.                *
*                                                                            *
*  Parameters - <r> means read-only, <w> means write-only, <wr> means both:  *
*           g <r>  - the graph                                               *
*     lab,ptn <rw> - used for the partition nest which defines the colouring *
*                  of g.  The initial colouring will be set by the program,  *
*                  using the same colour for every vertex, if                *
*                  options->defaultptn!=FALSE.  Otherwise, you must set it   *
*                  yourself (see the Guide). If options->getcanon!=FALSE,    *
*                  the contents of lab on return give the labelling of g     *
*                  corresponding to canong.  This does not change the        *
*                  initial colouring of g as defined by (lab,ptn), since     *
*                  the labelling is consistent with the colouring.           *
*     active  <r>  - If this is not NULL and options->defaultptn==FALSE,     *
*                  it is a set indicating the initial set of active colours. *
*                  See the Guide for details.                                *
*     orbits  <w>  - On return, orbits[i] contains the number of the         *
*                  least-numbered vertex in the same orbit as i, for         *
*                  i=0,1,...,n-1.                                            *
*    options  <r>  - A list of options.  See nauty.h and/or the Guide        *
*                  for details.                                              *
*      stats  <w>  - A list of statistics produced by the procedure.  See    *
*                  nauty.h and/or the Guide for details.                     *
*  workspace  <w>  - A chunk of memory for working storage.                  *
*  worksize   <r>  - The number of setwords in workspace.  See the Guide     *
*                  for guidance.                                             *
*          m  <r>  - The number of setwords in sets.  This must be at        *
*                  least ceil(n / WORDSIZE) and at most MAXM.                *
*          n  <r>  - The number of vertices.  This must be at least 1 and    *
*                  at most MAXN.                                             *
*     canong  <w>  - The canononically labelled isomorph of g.  This is      *
*                  only produced if options->getcanon!=FALSE, and can be     *
*                  given as NULL otherwise.                                  *
*                                                                            *
*  FUNCTIONS CALLED: firstpathnode(),updatecan()                             *
*                                                                            *
*****************************************************************************/
pub fn nauty(
    g_arg: &mut graph::Graph,
    nest: &mut PartitionNest,
    active_arg: Option<&Set>,
    orbits_arg: &mut Vec<usize>,
    options: &mut OptionBlk,
    _stats_arg: &mut StatBlk,
    canong_arg: &mut graph::Graph,
) -> Result<(), u8> {
    let n = g_arg.n();
    let mut nauty_env = NautyEnv::new(n);
    let mut _initstatus: u8;
    let _defltwork: Vec<Set>;
    let mut firstcode: Vec<usize> = vec![0; n + 2];
    let _canoncode: Vec<u8>;
    let mut firsttc: VecMap = VecMap::new();
    let mut active: Set;

    /* initialize everything: */
    active = Set::one(n, 0);
    if options.defaultptn {
        *nest = PartitionNest::default_n(n);
    } else {
        nest.set_to_infinity();
        match active_arg {
            Some(active_arg) => {
                active = active_arg.clone();
            }
            None => {
                active = nest.to_active_set();
            }
        }
    }
    _initstatus = 0;
    // OPTCALL(dispatch.init)
    if options.schreier {
        todo!();
    }
    nauty_env.orbits = (0..n).collect();
    let mut stats: StatBlk = StatBlk::new(n);
    nauty_env.fixedpts = Set::zeros(n);
    nauty_env.noncheaplevel = 1;
    nauty_env.eqlev_canon = -1;
    nauty_env.needshortprune = false;
    nauty_env.invarsuclevel = NAUTY_INFINITY;
    nauty_env.invapplics = 0;
    nauty_env.invsuccesses = 0;
    let mut partition = Partition::new(nest.clone(), 1);
    firstpathnode_nest(
        &g_arg,
        &mut partition,
        &mut active,
        &mut firstcode,
        &mut stats,
        options.tc_level,
        &mut firsttc,
        &mut nauty_env,
        options,
        canong_arg,
    )
    .map_err(err_nauty_to_nau)?;

    if options.getcanon != 0 {
        *canong_arg = g_arg.updatecan(&nauty_env.canon_partition, nauty_env.samerows);
    }
    stats.invarsuclevel = if nauty_env.invarsuclevel == NAUTY_INFINITY {
        0
    } else {
        nauty_env.invarsuclevel
    };
    stats.invapplics = nauty_env.invapplics;
    stats.invsuccesses = nauty_env.invsuccesses;
    if options.schreier {
        todo!();
    }
    *orbits_arg = nauty_env.orbits.clone();
    *nest = partition.nest;
    Ok(())
}

fn err_nauty_to_nau(nauty_err: i8) -> u8 {
    const NAUTY_ABORTED: i8 = -11;
    const NAUTY_KILLED: i8 = -12;
    match nauty_err {
        NAUTY_ABORTED => 4,
        NAUTY_KILLED => 5,
        _ => 0,
    }
}

/*****************************************************************************
*                                                                            *
*  firstpathnode(lab,ptn,level,numcells) produces a node on the leftmost     *
*  path down the tree.  The parameters describe the level and the current    *
*  colour partition.  The set of active cells is taken from the global set   *
*  'active'.  If the refined partition is not discrete, the leftmost child   *
*  is produced by calling firstpathnode, and the other children by calling   *
*  othernode.                                                                *
*  For MAXN=0 there is an extra parameter: the address of the parent tcell   *
*  structure.                                                                *
*  The value returned is the level to return to.                             *
*                                                                            *
*  FUNCTIONS CALLED: (*usernodeproc)(),doref(),cheapautom(),                 *
*                    firstterminal(),nextelement(),breakout(),               *
*                    firstpathnode(),othernode(),recover(),writestats(),     *
*                    (*userlevelproc)(),(*tcellproc)(),shortprune()          *
*                                                                            *
*****************************************************************************/
// 561
fn firstpathnode_nest(
    g_arg: &graph::Graph,
    partition: &mut Partition,
    mut active: &mut Set,
    firstcode: &mut Vec<usize>,
    stats: &mut StatBlk,
    tc_level: usize,
    firsttc: &mut VecMap,
    nauty_env: &mut NautyEnv,
    options: &mut OptionBlk,
    canong_arg: &mut graph::Graph,
) -> Result<usize, i8> {
    let n = g_arg.n();
    let mut rtnlevel: usize;
    let _childcount: usize;
    let mut qinvar: usize = 0;
    let mut refcode: usize = 0;
    let level = partition.level;
    let mut tcel: Option<Cell> = None;
    let mut tcell: Set = Set::zeros(n);

    stats.numnodes += 1;

    /* refine partition : */
    doref_nest(g_arg, partition, &mut qinvar, &mut active, &mut refcode);
    firstcode[partition.level] = refcode;
    if qinvar > 0 {
        todo!("qinvar always == 0");
    }
    if !partition.is_discrete() {
        let loc_tcel = maketargetcell(&g_arg, partition, tc_level, None);
        stats.tctotal += loc_tcel.len();
        nauty_env.firsttc[level] = loc_tcel.first_lab_index as isize;
        tcell = loc_tcel.to_set();
        tcel = Some(loc_tcel);
    } else {
        nauty_env.firsttc[level] = -1;
    }
    if partition.is_discrete() {
        firstterminal(partition, stats, nauty_env, options.getcanon);
        if let Some(_userlevelproc) = options.userlevelproc {
            todo!();
        }
        if let Some(_usercanonproc) = options.usercanonproc
            && options.getcanon != 0
        {
            *canong_arg = g_arg.updatecan(&nauty_env.canon_partition, nauty_env.samerows);
            nauty_env.samerows = n;
            todo!();
        }
        return Ok(partition.level - 1);
    }
    if nauty_env.noncheaplevel > partition.level && partition.cheapautom() {
        nauty_env.noncheaplevel = partition.level + 1;
    }
    /*
        let tcell = maketargetcell(g_arg, &partition, tc_level, None);
        stats.tctotal += tcell.len();
        firsttc.set(level, tcell.first_lab_index);
        if nauty_env.noncheaplevel >= level && !cheapautom {
            nauty_env.noncheaplevel += 1;
        }
    */
    /* use the elements of the target cell to produce the children: */
    let mut index = 0;
    let mut _childcount = 0;
    let cell_lab: Vec<usize> = tcel.as_ref().map(Cell::to_sorted_vec).unwrap_or_default();
    let tv1 = cell_lab[0];
    let tc = tcel.map(|c| c.first_lab_index).unwrap_or(usize::MAX);
    partition.advance();
    for tv in cell_lab.iter().copied() {
        if nauty_env.orbits[tv] == tv {
            partition.breakout(tc, tv);
            nauty_env.fixedpts.add_one(tv);
            nauty_env.cosetindex = tv;
            if tv == tv1 {
                rtnlevel = firstpathnode_nest(
                    g_arg, partition, active, firstcode, stats, tc_level, firsttc, nauty_env,
                    options, canong_arg,
                )
                .unwrap();
                _childcount = 1;
                nauty_env.gca_first = level;
                nauty_env.stabvertex = tv1;
            } else {
                rtnlevel = othernode(
                    g_arg, partition, active, stats, tc_level, firsttc, nauty_env, options,
                    canong_arg,
                );
                _childcount += 1;
            }
            if rtnlevel < level {
                return Ok(rtnlevel);
            }
            if nauty_env.needshortprune {
                tcell.shortprune(&nauty_env.workspace[nauty_env.fmptr_index]);
            }
            recover(partition, nauty_env, options.getcanon);
        }
        if nauty_env.orbits[tv] == tv1 {
            index += 1
        }
    }
    stats.multiply_grpsize(index as f64);
    if cell_lab.len() == index && nauty_env.allsamelevel == partition.level + 1 {
        nauty_env.allsamelevel -= 1;
    }
    if options.writemarkers {
        todo!();
    }
    if let Some(_userlevelproc) = options.userlevelproc {
        todo!();
    }
    Ok(partition.level - 1)
}

/*****************************************************************************
*                                                                            *
*  othernode(lab,ptn,level,numcells) produces a node other than an ancestor  *
*  of the first leaf.  The parameters describe the level and the colour      *
*  partition.  The list of active cells is found in the global set 'active'. *
*  The value returned is the level to return to.                             *
*                                                                            *
*  FUNCTIONS CALLED: (*usernodeproc)(),doref(),refine(),recover(),           *
*                    processnode(),cheapautom(),(*tcellproc)(),shortprune(), *
*                    nextelement(),breakout(),othernode(),longprune()        *
*                                                                            *
*****************************************************************************/
// 720
fn othernode(
    g_arg: &graph::Graph,
    partition: &mut Partition,
    mut active: &mut Set,
    stats: &mut StatBlk,
    tc_level: usize,
    firsttc: &mut VecMap,
    nauty_env: &mut NautyEnv,
    options: &mut OptionBlk,
    canong_arg: &mut graph::Graph,
) -> usize {
    let n = g_arg.n();
    let _index: usize;
    let mut _rtnlevel: usize;
    let _childcount: usize;
    let mut qinvar: usize = 0;
    let mut refcode: usize = 0;
    let mut code: u16 = 0;
    let mut partition = partition;
    let level = partition.level;
    let _cheapautom = partition.cheapautom();

    stats.numnodes += 1;
    /* refine partition : */
    doref_nest(
        g_arg,
        &mut partition,
        &mut qinvar,
        &mut active,
        &mut refcode,
    );
    code = refcode as u16;

    if qinvar > 0 {
        nauty_env.invapplics += 1;
        if qinvar == 2 {
            nauty_env.invsuccesses += 1;
            if level < nauty_env.invarsuclevel {
                nauty_env.invarsuclevel = level;
            }
        }
    }

    if nauty_env.eqlev_first == level - 1 && code == nauty_env.firstcode[level] {
        nauty_env.eqlev_first = level;
    }
    if options.getcanon != 0 {
        if nauty_env.eqlev_canon == level as isize - 1 {
            if code < nauty_env.canoncode[level] {
                nauty_env.comp_canon = -1;
            } else if code > nauty_env.canoncode[level] {
                nauty_env.comp_canon = 1;
            } else {
                nauty_env.comp_canon = 0;
                nauty_env.eqlev_canon = level as isize;
            }
        }
        if nauty_env.comp_canon > 0 {
            nauty_env.canoncode[level] = code;
        }
    }

    let mut tc: Option<usize> = None;
    let mut tcell = Set::zeros(n);
    if !partition.is_discrete()
        && (nauty_env.eqlev_first == level || (options.getcanon != 0 && nauty_env.comp_canon >= 0))
    {
        let tcel;
        if options.getcanon == 0 || nauty_env.comp_canon < 0 {
            tcel = maketargetcell(&g_arg, &mut partition, tc_level, Some(firsttc.get(level)));
            tc = Some(tcel.first_lab_index);
            if tcel.first_lab_index != firsttc.get(level) {
                nauty_env.eqlev_first = level - 1;
            }
        } else {
            tcel = maketargetcell(&g_arg, &mut partition, tc_level, None);
        }
        stats.tctotal += tcel.len();
        tcell = tcel.to_set();
    }
    if let Some(_usernodeproc) = options.usernodeproc {
        todo!()
    }

    /* call processnode to classify the type of this node: */
    let mut rtnlevel = processnode(g_arg, partition, nauty_env, options, stats, canong_arg);
    if rtnlevel < partition.level {
        /* keep returning if necessary */
        return rtnlevel;
    }
    if nauty_env.needshortprune {
        nauty_env.needshortprune = false;
        tcell.shortprune(&nauty_env.workspace[nauty_env.fmptr_index]);
    }
    if !partition.cheapautom() {
        nauty_env.noncheaplevel = partition.level + 1;
    }

    /* use the elements of the target cell to produce the children: */
    let tv1 = tcell.first_one();
    for tv in tcell.ones_iter() {
        partition.breakout(tc.unwrap(), tv);
        nauty_env.fixedpts.set(tv, true);
        rtnlevel = othernode(
            g_arg, partition, active, stats, tc_level, firsttc, nauty_env, options, canong_arg,
        );
        nauty_env.fixedpts.set(tv, false);
        if rtnlevel < partition.level {
            return rtnlevel;
        }
        /* use stored automorphism data to prune target cell: */
        if nauty_env.needshortprune {
            nauty_env.needshortprune = false;
            tcell.shortprune(&nauty_env.workspace[nauty_env.fmptr_index]);
        }
        if let Some(tv1) = tv1
            && tv == tv1
        {
            tcell = tcell.longprune(
                &nauty_env.fixedpts,
                &nauty_env.workspace[..nauty_env.fmptr_index],
            )
        }
        recover(partition, nauty_env, options.getcanon);
    }
    partition.level - 1
}

/*****************************************************************************
*                                                                            *
*  Process the first leaf of the tree.                                       *
*                                                                            *
*  FUNCTIONS CALLED: NONE                                                    *
*                                                                            *
*****************************************************************************/
//866

fn firstterminal(
    partition: &Partition,
    stats: &mut StatBlk,
    nauty_env: &mut NautyEnv,
    getcanon: u8,
) {
    let level = partition.level;
    stats.maxlevel = level;
    nauty_env.gca_first = level;
    nauty_env.allsamelevel = level;
    nauty_env.eqlev_first = level;
    nauty_env.firstcode[level + 1] = 0o77777;
    nauty_env.firsttc[level + 1] = -1;

    nauty_env.first_partition = partition.clone();

    if getcanon != 0 {
        nauty_env.canonlevel = level;
        nauty_env.eqlev_canon = level as isize;
        nauty_env.gca_canon = level;
        nauty_env.comp_canon = 0;
        nauty_env.samerows = 0;
        nauty_env.canon_partition = partition.clone();
        nauty_env.canoncode[0..=level].copy_from_slice(&nauty_env.firstcode[0..=level]);
        nauty_env.canoncode[level + 1] = 0o77777;
        stats.canupdates = 1;
    }
}

#[derive(PartialEq, Eq)]
enum ProcessNodeCode {
    /* lab is equivalent to firstlab */
    Zero,
    /* lab is equivalent to firstlab */
    One(Vec<usize>),
    /* lab is equivalent to canonlab */
    Two(Vec<usize>),
    /* lab is better than canonlab */
    Three,
    /* non-automorphism terminal node */
    Four,
}
/*****************************************************************************
*                                                                            *
*  Process a node other than the first leaf or its ancestors.  It is first   *
*  classified into one of five types and then action is taken appropriate    *
*  to that type.  The types are                                              *
*                                                                            *
*  0:   Nothing unusual.  This is just a node internal to the tree whose     *
*         children need to be generated sometime.                            *
*  1:   This is a leaf equivalent to the first leaf.  The mapping from       *
*         firstlab to lab is thus an automorphism.  After processing the     *
*         automorphism, we can return all the way to the closest invocation  *
*         of firstpathnode.                                                  *
*  2:   This is a leaf equivalent to the bsf leaf.  Again, we have found an  *
*         automorphism, but it may or may not be as useful as one from a     *
*         type-1 node.  Return as far up the tree as possible.               *
*  3:   This is a new bsf node, provably better than the previous bsf node.  *
*         After updating canonlab etc., treat it the same as type 4.         *
*  4:   This is a leaf for which we can prove that no descendant is          *
*         equivalent to the first or bsf leaf or better than the bsf leaf.   *
*         Return up the tree as far as possible, but this may only be by     *
*         one level.                                                         *
*                                                                            *
*  Types 2 and 3 can't occur if getcanon==FALSE.                             *
*  The value returned is the level in the tree to return to, which can be    *
*  anywhere up to the closest invocation of firstpathnode.                   *
*                                                                            *
*  FUNCTIONS CALLED:    isautom(),updatecan(),testcanlab(),fmperm(),         *
*                       writeperm(),(*userautomproc)(),orbjoin(),            *
*                       shortprune(),fmptn()                                 *
*                                                                            *
*****************************************************************************/
// 923
fn processnode(
    g: &graph::Graph,
    partition: &Partition,
    nauty_env: &mut NautyEnv,
    options: &mut OptionBlk,
    stats: &mut StatBlk,
    canong_arg: &mut graph::Graph,
) -> usize {
    let mut code: ProcessNodeCode = ProcessNodeCode::Zero;
    let mut sr = 0;

    if nauty_env.eqlev_first != partition.level
        && (options.getcanon == 0 || nauty_env.comp_canon < 0)
    {
        code = ProcessNodeCode::Four;
    } else if partition.is_discrete() {
        if nauty_env.eqlev_first == partition.level {
            let workperm = partition.permutation2(&nauty_env.first_partition);
            if nauty_env.gca_first >= nauty_env.noncheaplevel || isautom(g, &workperm) {
                code = ProcessNodeCode::One(workperm);
            }
        }

        if code == ProcessNodeCode::Zero {
            if options.getcanon != 0 {
                if nauty_env.comp_canon == 0 {
                    if partition.level < nauty_env.canonlevel {
                        nauty_env.comp_canon = 1;
                    } else {
                        *canong_arg = g.updatecan(&nauty_env.canon_partition, nauty_env.samerows);
                        nauty_env.samerows = g.n();
                        nauty_env.comp_canon = g.testcanlab(canong_arg, partition, &mut sr)
                    }
                }
                if nauty_env.comp_canon == 0 {
                    code = ProcessNodeCode::Two(partition.permutation2(&nauty_env.canon_partition));
                } else if nauty_env.comp_canon > 0 {
                    code = ProcessNodeCode::Three
                } else {
                    code = ProcessNodeCode::Four;
                }
            }
        }

        if code != ProcessNodeCode::Zero && partition.level > stats.maxlevel {
            stats.maxlevel = partition.level
        }
    }

    match code {
        ProcessNodeCode::Zero => {
            /* nothing unusual noticed */
            return partition.level;
        }
        ProcessNodeCode::One(workperm) => {
            /* lab is equivalent to firstlab */
            if nauty_env.fmptr_index == nauty_env.workspace.len() {
                nauty_env.fmptr_index -= 2;
            }
            (
                nauty_env.workspace[nauty_env.fmptr_index],
                nauty_env.workspace[nauty_env.fmptr_index + 1],
            ) = fmperm(&workperm);
            nauty_env.fmptr_index += 2;
            if options.writeautoms {
                writeperm(
                    options
                        .outfile
                        .as_ref()
                        .expect("outfile")
                        .borrow_mut()
                        .by_ref(),
                    &workperm,
                    options.cartesian,
                    options.linelength,
                    nauty_env,
                );
            }
            stats.numorbits = orbjoin(&mut nauty_env.orbits, &workperm);
            stats.numgenerators += 1;
            if let Some(userautomproc) = options.userautomproc.as_mut() {
                userautomproc.userautomproc(
                    stats.numgenerators,
                    &workperm,
                    &nauty_env.orbits,
                    stats.numorbits,
                    nauty_env.stabvertex,
                    g.n(),
                )
            }
            if options.schreier {
                todo!("addgenerator(&gp,&gens,workperm,n)");
            }
            if nauty_env.orbits[nauty_env.cosetindex] < nauty_env.cosetindex {
                return nauty_env.gca_first;
            }
            if nauty_env.gca_canon != nauty_env.gca_first {
                nauty_env.needshortprune = true;
            }
            return nauty_env.gca_canon;
        }
        ProcessNodeCode::Two(workperm) => {
            /* lab is equivalent to canonlab */
            if nauty_env.fmptr_index == nauty_env.workspace.len() {
                nauty_env.fmptr_index -= 2;
            }
            (
                nauty_env.workspace[nauty_env.fmptr_index],
                nauty_env.workspace[nauty_env.fmptr_index + 1],
            ) = fmperm(&workperm);
            let save = stats.numorbits;
            stats.numorbits = orbjoin(&mut nauty_env.orbits, &workperm);
            if stats.numorbits == save {
                if nauty_env.gca_canon != nauty_env.gca_first {
                    nauty_env.needshortprune = true;
                }
                return nauty_env.gca_canon;
            }
            if options.writeautoms {
                writeperm(
                    options
                        .outfile
                        .as_ref()
                        .expect("outfile")
                        .borrow_mut()
                        .by_ref(),
                    &workperm,
                    options.cartesian,
                    options.linelength,
                    nauty_env,
                );
            }
            stats.numgenerators += 1;
            if let Some(userautomproc) = options.userautomproc.as_mut() {
                userautomproc.userautomproc(
                    stats.numgenerators,
                    &workperm,
                    &nauty_env.orbits,
                    stats.numorbits,
                    nauty_env.stabvertex,
                    g.n(),
                )
            }
            if options.schreier {
                todo!("addgenerator(&gp,&gens,workperm,n)");
            }
            if nauty_env.orbits[nauty_env.cosetindex] < nauty_env.cosetindex {
                return nauty_env.gca_first;
            }
            if nauty_env.gca_canon != nauty_env.gca_first {
                nauty_env.needshortprune = true;
            }
            return nauty_env.gca_canon;
        }
        ProcessNodeCode::Three => {
            /* lab is better than canonlab */
            stats.canupdates += 1;
            nauty_env.canon_partition = partition.clone();
            nauty_env.gca_canon = partition.level;
            nauty_env.eqlev_canon = partition.level as isize;
            nauty_env.canonlevel = partition.level;
            nauty_env.comp_canon = 0;
            nauty_env.canoncode[partition.level + 1] = 0o77777;
            nauty_env.samerows = sr;
            if options.getcanon != 0 && options.usercanonproc.is_some() {
                todo!();
            }
        }
        ProcessNodeCode::Four => {
            /* non-automorphism terminal node */
            stats.numbadleaves += 1;
        }
    }
    /* only cases 3 and 4 get this far: */
    let ispruneok;
    if partition.level != nauty_env.noncheaplevel {
        ispruneok = true;
        if nauty_env.fmptr_index == nauty_env.workspace.len() {
            nauty_env.fmptr_index -= 2;
        }
        (
            nauty_env.workspace[nauty_env.fmptr_index],
            nauty_env.workspace[nauty_env.fmptr_index + 1],
        ) = partition.fmptn();
        nauty_env.fmptr_index += 2;
    } else {
        ispruneok = false;
    }
    let save = if nauty_env.allsamelevel as isize > nauty_env.eqlev_canon {
        nauty_env.allsamelevel - 1
    } else {
        nauty_env.eqlev_canon as usize
    };
    let newlevel = if nauty_env.noncheaplevel <= save {
        nauty_env.allsamelevel - 1
    } else {
        save
    };
    if ispruneok && newlevel != nauty_env.gca_first {
        nauty_env.needshortprune = true;
    }
    newlevel
}

/*****************************************************************************
*                                                                            *
*  Recover the partition nest at level 'level' and update various other      *
*  parameters.                                                               *
*                                                                            *
*  FUNCTIONS CALLED: NONE                                                    *
*                                                                            *
*****************************************************************************/
// 1068
fn recover(partition: &mut Partition, nauty_env: &mut NautyEnv, getcanon: u8) {
    partition.recover();
    nauty_env.recover(getcanon, partition.level);
}
