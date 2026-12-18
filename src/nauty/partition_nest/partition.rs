use super::PartitionNest;
use super::partition_nest_chunk_by::PartitionNestChunkBy;
use crate::nauty::Set;
use crate::nauty::partition_nest::partition::cell::Cell;
use crate::nauty::partition_nest::partition::cell_mut::CellMut;
use crate::nauty::partition_nest::partition::partition_splitter_cells_iter_mut::PartitionSplitterCellsIterMut;
use crate::nauty::{NAUTY_INFINITY, SetTrait, graph};
use bitvec::bitvec;
use bitvec::order::Msb0;
use std::fmt::Display;
use std::mem::swap;
use std::ops::Index;
use std::writeln;

pub mod cell;
pub mod cell_mut;
mod partition_cells_iter;
mod partition_cells_iter_mut;
mod partition_splitter_cells_iter_mut;
mod partition_subset;
mod splitter_cell_mut;

#[derive(Default, PartialEq, Debug, Clone)]
pub struct Partition {
    pub(crate) nest: PartitionNest,
    pub(crate) level: usize,
}

impl Partition {
    pub fn new(nest: PartitionNest, level: usize) -> Self {
        Self { nest, level }
    }

    pub fn string(&self) -> String {
        self.nest.partition_string(self.level)
    }

    pub fn numcells(&self) -> usize {
        self.nest.ptn.iter().filter(|i| **i <= self.level).count()
    }

    pub fn is_discrete(&self) -> bool {
        self.nest.ptn.iter().all(|i| *i <= self.level)
    }

    pub fn is_cell_end(&self, i: usize) -> bool {
        self.nest.ptn[i] <= self.level
    }

    pub fn find_non_singleton_index(&self) -> Option<usize> {
        self.nest.ptn.iter().find(|i| **i > self.level).copied()
    }

    pub fn find_non_singleton(&self) -> Option<Cell<'_>> {
        self.cells().find(|c| c.len() > 1)
    }

    /// last index of cell containing i for partition of given level
    pub fn cell_end(&self, i: usize) -> usize {
        let mut end = i;
        while !self.is_cell_end(end) {
            end += 1;
        }
        end
    }

    /// Set with bits on corresponding to the values of the cell starting at `start`
    pub fn get_splitters(&self, start: usize) -> Set {
        let mut set = bitvec![usize, Msb0; 0; self.nest.lab.len()];
        for i in start..=self.cell_end(start) {
            set.set(self.nest.lab[i], true);
        }
        set
    }

    pub fn raw_cells(&self) -> PartitionNestChunkBy<'_> {
        self.nest.chunk_by(self.level)
    }

    pub fn cells(&self) -> partition_cells_iter::PartitionCellsIter<'_> {
        partition_cells_iter::PartitionCellsIter {
            partition: self,
            index: 0,
        }
    }

    pub fn cells_mut(&mut self) -> partition_cells_iter_mut::PartitionCellsIterMut<'_> {
        partition_cells_iter_mut::PartitionCellsIterMut {
            partition: self,
            index: 0,
        }
    }

    pub fn splitter_cells_mut(
        &mut self,
        i: usize,
    ) -> (PartitionSplitterCellsIterMut<'_>, CellMut<'_>) {
        PartitionSplitterCellsIterMut::new(self, i)
    }

    pub fn non_singleton_starts(&self) -> Vec<usize> {
        self.cells()
            .filter(|c| c.len() > 1)
            .map(|c| c.first_lab_index)
            .collect()
    }

    pub fn split(&mut self, i: usize) {
        self.nest.lab[i] = self.level;
    }

    pub(crate) fn len(&self) -> usize {
        self.nest.lab.len()
    }

    pub fn get_cell<'a>(&'a self, i: usize) -> Cell<'a> {
        assert!(i == 0 || self.nest.ptn[i - 1] >= self.level);
        Cell {
            partition: self,
            first_lab_index: i,
            cell_lab: &self.nest.lab[i..=self.cell_end(i)],
        }
    }

    pub fn get_cell_mut<'a>(&'a mut self, i: usize) -> CellMut<'a> {
        assert!(i == 0 || self.nest.ptn[i - 1] >= self.level);
        let cell_end = self.cell_end(i);
        CellMut {
            level: self.level,
            first_lab_index: i,
            cell_lab: &mut self.nest.lab[i..=cell_end],
            cell_ptn: &mut self.nest.ptn[i..=cell_end],
        }
    }

    /*****************************************************************************
     *                                                                            *
     *  bestcell(g,lab,ptn,level,tc_level,m,n) returns the index in lab of the    *
     *  start of the "best non-singleton cell" for fixing.  If there is no        *
     *  non-singleton cell it returns n.                                          *
     *  This implementation finds the first cell which is non-trivially joined    *
     *  to the greatest number of other cells.                                    *
     *                                                                            *
     *  GLOBALS ACCESSED: bit<r>,workperm<rw>,workset<rw>,bucket<rw>              *
     *                                                                            *
     *****************************************************************************/
    // naugraph.c l530
    pub fn bestcell<'a>(&'a self, g: &graph::Graph) -> Cell<'a> {
        let non_singleton_cells: Vec<Cell> = self.cells().filter(|c| c.len() > 1).collect();
        let mut neighbours_counts: Vec<usize> = vec![0; non_singleton_cells.len()];
        for v2 in 1..non_singleton_cells.len() {
            let workset = non_singleton_cells[v2].to_set();
            println!("{workset:?}");
            for v1 in 0..v2 {
                // Q why do we test only the first vertex of non_singleton_cells[v1]?
                let first_cell_index = non_singleton_cells[v1][0];
                let gp = &g.0[first_cell_index];
                println!("{gp:?}");
                let set1 = workset.clone() & gp.clone();
                let set2 = workset.clone() & !gp.clone();
                if set1.any() && set2.any() {
                    neighbours_counts[v1] += 1;
                    neighbours_counts[v2] += 1;
                }
            }
        }
        non_singleton_cells
            .into_iter()
            .zip(neighbours_counts)
            .rev()
            .max_by(|(_, cnt0), (_, cnt1)| cnt0.cmp(cnt1))
            .map(|(cell, _)| cell)
            .expect("bestcell")
    }

    pub fn bestcell_mut(&mut self, g: &graph::Graph) -> CellMut<'_> {
        let i = self.bestcell(g).first_lab_index;
        self.get_cell_mut(i)
    }

    /*****************************************************************************
     *                                                                            *
     *  cheapautom(ptn,level,digraph,n) returns TRUE if the partition at the      *
     *  specified level in the partition nest (lab,ptn) {lab is not needed here}  *
     *  satisfies a simple sufficient condition for its cells to be the orbits of *
     *  some subgroup of the automorphism group.  Otherwise it returns FALSE.     *
     *  It always returns FALSE if digraph!=FALSE.                                *
     *                                                                            *
     *  nauty assumes that this function will always return TRUE for any          *
     *  partition finer than one for which it returns TRUE.                       *
     *                                                                            *
     *****************************************************************************/
    // naugraph.c 495
    pub fn cheapautom(&self) -> bool {
        let mut k = self.len();
        let mut nnt = 0;
        for c in self.cells() {
            k -= 1;
            if !c.is_discrete() {
                nnt += 1;
            }
        }
        k <= nnt + 1 || k <= 4
    }

    /*****************************************************************************
     *                                                                            *
     *  breakout(lab,ptn,level,tc,tv,active,m) operates on the partition at       *
     *  the specified level in the partition nest (lab,ptn).  It finds the        *
     *  element tv, which is in the cell C starting at index tc in lab (it had    *
     *  better be) and splits C in the two cells {tv} and C\{tv}, in that order.  *
     *  It also sets the set active to contain just the element tc.               *
     *                                                                            *
     *  GLOBALS ACCESSED: bit<r>                                                  *
     *                                                                            *
     *****************************************************************************/
    // nautil.c 613
    /// isolate vertex tv in one cell, and other ones
    /// in another.
    pub fn breakout(&mut self, tc: usize, tv: usize) {
        let lab = &mut self.nest.lab;
        let mut tmp = tv;
        swap(&mut tmp, &mut lab[tc]);
        let mut i = tc + 1;
        while tmp != tv {
            swap(&mut tmp, &mut lab[i]);
            i += 1;
        }
        self.nest.ptn[tc] = self.level;
    }

    pub fn advance(&mut self) {
        self.level += 1;
    }

    pub fn next(self) -> Self {
        Self {
            nest: self.nest,
            level: self.level + 1,
        }
    }

    pub fn permutation1(&self) -> Vec<usize> {
        let mut perm = vec![0; self.len()];
        for i in 0..self.len() {
            perm[self[i]] = i;
        }
        perm
    }

    pub fn permutation2(&self, other: &Partition) -> Vec<usize> {
        assert_eq!(self.len(), other.len());
        let mut perm = vec![0; self.len()];
        for i in 0..self.len() {
            perm[other[i]] = self[i];
        }
        perm
    }

    /*****************************************************************************
     *                                                                            *
     *  fmptn(lab,ptn,level,fix,mcr,m,n) uses the partition at the specified      *
     *  level in the partition nest (lab,ptn) to make sets fix and mcr.  fix      *
     *  represents the points in trivial cells of the partition, while mcr        *
     *  represents those points which are least in their cells.                   *
     *                                                                            *
     *  GLOBALS ACCESSED: bit<r>                                                  *
     *                                                                            *
     *****************************************************************************/
    //nautil.c 425
    pub fn fmptn(&self) -> (Set, Set) {
        let mut fix = Set::zeros(self.len());
        let mut mcr = Set::zeros(self.len());

        for cell in self.cells() {
            if cell.is_discrete() {
                fix.set(cell[0], true);
                mcr.set(cell[0], true);
            } else {
                mcr.set(cell.lmin().expect("lmin"), true);
            }
        }
        (fix, mcr)
    }

    pub fn recover(&mut self) {
        for p in self.nest.ptn.iter_mut() {
            if *p > self.level {
                *p = NAUTY_INFINITY;
            }
        }
    }

    pub(crate) fn cheapacc(&self, code: isize) -> bool {
        let numcells = self.numcells();
        let n = self.len();
        if code > 0 || numcells + 4 >= n {
            return true;
        } else if numcells + 5 == n {
            let j1 = self.nest.ptn[..=n - 2]
                .iter()
                .rfind(|ptn| **ptn == 0)
                .copied()
                .unwrap_or_default();
            if n - j1 != 5 {
                return true;
            }
        } else {
            let mut j1 = n;
            let mut j0 = 0;
            for mut i1 in 0..n {
                j1 -= 1;
                if (self.nest.ptn[i1] > 0) {
                    j0 += 1;
                    i1 += 1;
                    while self.nest.ptn[i1] > 0 {
                        i1 += 1;
                    }
                }
            }
            if j1 <= j0 + 1 {
                return true;
            }
        }
        false
    }
}

impl Index<usize> for Partition {
    type Output = usize;

    fn index(&self, index: usize) -> &Self::Output {
        &self.nest.lab[index]
    }
}

impl Display for Partition {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let l = self.level;
        writeln!(f, "{l}:  {}", self.nest.partition_string(l))
    }
}

#[cfg(test)]
mod test {
    use std::assert_eq;

    use super::*;
    use crate::nauty::{NAUTY_INFINITY, partition_nest::partition::Partition};
    use test_case::test_case;

    const LAB: &[usize] = &[4, 6, 2, 0, 8, 7, 5, 9, 3, 1];
    const PTN: &[usize] = &[4, 3, 4, 1, 2, 4, 4, 0, 2, 0];

    #[test]
    fn test_is_discrete_4() {
        let partition4 = Partition::new(PartitionNest::new(LAB.to_vec(), PTN.to_vec()), 4);
        assert!(partition4.is_discrete());
        assert_eq!(partition4.numcells(), partition4.len());
        assert_eq!(partition4.string(), "4 | 6 | 2 | 0 | 8 | 7 | 5 | 9 | 3 | 1");
    }

    #[test]
    fn test_is_not_discrete_3() {
        let partition3 = Partition::new(PartitionNest::new(LAB.to_vec(), PTN.to_vec()), 3);
        assert!(!partition3.is_discrete());
        assert_eq!(partition3.numcells(), 6);
        assert_eq!(partition3.string(), "4, 6 | 2, 0 | 8 | 7, 5, 9 | 3 | 1");
    }

    #[test]
    fn test_best_cell() {
        // let g = Graph::from_u32(&[201326592, 67108864, 0, 0, 2147483648, 3221225472]);
        let g = graph::Graph::from_edges(6, &[(0, 4), (0, 5), (1, 5)]);
        // println!("{}", g.to_matrix());
        // E?b? // println!("{}", g.to_graph6());
        let nest = PartitionNest::new(
            [2, 3, 1, 4, 5, 0].to_vec(),
            [NAUTY_INFINITY, 0, NAUTY_INFINITY, 0, NAUTY_INFINITY, 0].to_vec(),
        );
        let partition = Partition::new(nest, 1);
        let best_cell = partition.bestcell(&g);
        assert_eq!(best_cell.first_lab_index, 2);
    }

    #[test_case(Partition::new(PartitionNest::new(vec![0, 1], vec![1, 0]), 1), 0, true)]
    fn test_cheapacc(partition: Partition, code: isize, expected: bool) {
        assert_eq!(partition.cheapacc(code), expected);
    }

    #[test]
    fn test_breakout() {
        let mut p = Partition::new(
            PartitionNest::new(vec![1, 0, 2], vec![0, NAUTY_INFINITY, 0]),
            2,
        );
        p.breakout(1, 0);
        assert_eq!(
            p,
            Partition::new(PartitionNest::new(vec![1, 0, 2], vec![0, 2, 0]), 2,)
        );
    }
}
