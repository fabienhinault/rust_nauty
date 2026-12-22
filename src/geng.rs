use crate::{
    cli::GengCli,
    env::Env,
    graph::Graph,
    level_data::LevelData,
    nauty::{
        OptionBlk, Set, SetTrait, StatBlk,
        active::Active,
        graph, nauty,
        partition_nest::{
            PartitionNest,
            partition::{Partition, cell_mut::SplitResult},
        },
    },
};
use bitvec::prelude::BitVec;
use itertools::Itertools;

#[inline(always)]
fn xbit(i: usize) -> usize {
    1 << i
}

impl Graph {
    /* Return TRUE iff there is a K4 including the last vertex */
    // geng.c 1469
    pub fn hask4(&self) -> bool {
        todo!();
        false
    }

    /* Return TRUE if there is a claw (induced K(1,3)) involving the last vertex */
    // geng.c 1492
    pub fn hasclaw(&self) -> bool {
        todo!();
        false
    }

    /* This function speeds up the generation of connected graphs
    with not many edges. */
    // 658
    pub fn connpreprune(&self, maxn: usize, maxe: usize) -> bool {
        if self.n() == maxn || maxe - maxn >= 5 {
            return false;
        }

        let ne = self.edge_count();
        let mut nc = 0;
        let mut notvisited = Set::ones(self.n());
        while notvisited.any() {
            nc += 1;
            let mut queue = notvisited.masked_from(notvisited.last_one().expect("last_one"));
            while queue.any() {
                let i = queue.takebit();
                notvisited.set(i, false);
                queue |= self.0[i].clone() & notvisited.clone();
            }
        }
        ne - self.n() + nc > maxe - maxn + 1
    }
}

pub struct Extender {
    pub maxn: usize,
    pub mindeg: usize,
    pub connec_predicate: fn(&Graph) -> bool,
    pub filter_predicates: Vec<fn(&Graph, maxn: usize, maxe: usize) -> bool>,
    pub canonise: bool,
    pub args: GengCli,
    pub min_splitlevel: usize,
    pub multiplicity: usize,
    pub env: Env,
}

impl Extender {
    /* decide if n in theta(g+x) -  version for n+1 < maxn */
    // 1711
    fn accept1(&self, g: &Graph, x: usize, data: &mut LevelData) -> Option<(Graph, bool)> {
        let n = g.n();
        let nx = n + 1;
        let mut gx = g.clone();
        gx.push(Set::from_sym_usize(x, nx));
        if !self.all_filter_predicates(&gx) {
            return None;
        }
        let nest = gx.degs_partition_nest();
        let mut active = Set::zeros(nx);
        active.set(0, true);
        if let Some(extra_zero_index) = nest.first_extra_zero() {
            active.set(extra_zero_index + 1, true);
        }
        let mut active = Active(active);
        let mut code = 0;
        let mut partition = Partition { nest, level: 0 };
        refinexx(&gx, &mut partition, &mut active, false, &mut code);
        if code < 0 {
            return None;
        }
        if partition.is_discrete() {
            return Some((gx, true));
        }
        let mut options: OptionBlk = OptionBlk {
            getcanon: 1,
            defaultptn: false,
            userautomproc: Some(data),
            tc_level: 100,
            ..Default::default()
        };
        let active = BitVec::zeros(nx);
        let mut orbits: Vec<usize> = vec![];
        let mut h: Graph = Graph::no_edge(nx);
        let mut stats: StatBlk = StatBlk::default();
        let _ = nauty(
            &mut gx,
            &mut partition.nest,
            Some(&active),
            &mut orbits,
            &mut options,
            &mut stats,
            &mut h,
        );
        options.userautomproc = None;
        if orbits[partition[n]] == orbits[n] {
            Some((gx, stats.numorbits == nx))
        } else {
            None
        }
    }

    fn all_filter_predicates(&self, gx: &Graph) -> bool {
        self.filter_predicates
            .iter()
            .all(|f| f(gx, self.maxn, self.args.maxe()))
    }

    /* decide if n in theta(g+x)  --  version for n+1 == maxn */
    // 1935
    #[allow(clippy::too_many_arguments)]
    fn accept2(&self, g: &Graph, x: usize, nuniq: bool, data: &mut LevelData) -> Option<Graph> {
        let n = g.n();
        let nx = n + 1;
        let mut gx = g.clone();
        gx.push(Set::from_sym_usize(x, nx));
        if !self.all_filter_predicates(&gx) {
            return None;
        }
        if nuniq {
            return Some(gx);
        }
        let mut nest = gx.degs_partition_nest();
        let active = match distance_invariant_active(&gx, &mut nest) {
            Ok(active) => active,
            Err(value) => return value.then_some(gx),
        };
        let mut active = Active(active);
        let mut code = 0;
        let mut partition = Partition { nest, level: 0 };
        refinexx(&gx, &mut partition, &mut active, false, &mut code);
        if code < 0 {
            return None;
        }
        let cheapacc: bool = partition.cheapacc(code);
        if cheapacc {
            return Some(gx);
        }

        let mut options: OptionBlk = OptionBlk::<'_> {
            getcanon: 1,
            defaultptn: false,
            userautomproc: Some(data),
            ..Default::default()
        };
        let active = BitVec::zeros(nx);
        let mut orbits: Vec<usize> = vec![];
        let mut h: Graph = Graph::no_edge(nx);
        let mut stats: StatBlk = StatBlk::default();
        let _ = nauty(
            &mut gx,
            &mut partition.nest,
            Some(&active),
            &mut orbits,
            &mut options,
            &mut stats,
            &mut h,
        );
        options.userautomproc = None;
        if orbits[partition[n]] == orbits[n] {
            Some(gx)
        } else {
            None
        }
    }

    /* extend from n to n+1 -- version for general graphs */
    // 2314
    #[allow(clippy::too_many_arguments)]
    pub fn genextend(
        &self,
        g: graph::Graph,
        ne: usize,
        rigid: bool,
        xlb: usize,
        xub: usize,
        ecount: &mut [usize],
        data: &mut Vec<LevelData>,
        nodes: &mut Vec<usize>,
        splitlevel: &mut isize,
    ) {
        let n = g.n();
        let nx = n + 1;
        nodes[n] += 1;
        let stepper = match self.init_extend(g, xlb, xub, data) {
            Some(value) => value,
            None => return,
        };
        if nx == self.maxn {
            stepper.print_leaves(ne, rigid, ecount, data);
        } else {
            stepper.extend1(ne, rigid, ecount, data, nodes, splitlevel);
        }
        if n == *splitlevel as usize - 1
            && n >= self.min_splitlevel
            && nodes[n] >= self.multiplicity
        {
            *splitlevel -= 1;
        }
    }

    fn init_extend<'a>(
        &'a self,
        g: Graph,
        xlb: usize,
        xub: usize,
        data: &mut Vec<LevelData>,
    ) -> Option<ExtendStepper<'a>> {
        let n = g.n();
        let deg = (0..n).map(|i| g.deg(i)).collect_vec();
        let mut xlb = xlb;
        let nx = n + 1;
        let dmax = deg[n - 1];
        let dcrit: Option<usize> = (self.mindeg + n).checked_sub(self.maxn);
        let (d, dlow) = d_dlow(n, deg, dmax, dcrit);
        if xlb == dmax && d.count_ones() as usize + dmax > n {
            xlb += 1;
        }
        if nx == self.maxn && xlb < self.mindeg {
            xlb = self.mindeg;
        }
        if xlb > xub {
            return None;
        }
        let imin = data[n].xstart[xlb];
        let imax = data[n].xstart[xub + 1];
        let xorb = data[n].xorb.clone();
        Some(ExtendStepper {
            g,
            dmax,
            d,
            dlow,
            imin,
            imax,
            xorb,
            extender: self,
        })
    }
}

fn distance_invariant_active(gx: &Graph, nest: &mut PartitionNest) -> Result<Set, bool> {
    let nx = gx.n();
    let n = nx - 1;
    let mut active = Set::zeros(nx);
    active.set(0, true);
    match nest.first_extra_zero() {
        None => {
            let invar = gx.distinvar();
            match invar {
                None => return Err(false),
                Some(invar) => {
                    let j0 = nest.apply_distance_invariant(0, &invar);
                    if j0 > 0 {
                        if j0 == n {
                            return Err(true);
                        }
                        active.set(j0, true);
                    }
                }
            }
        }
        Some(extra_zero_index) => {
            active.set(extra_zero_index + 1, true);
            let mut vmax: Set = Set::zeros(nx);
            for i in (extra_zero_index + 1)..nx {
                vmax.set(nest[i], true);
            }
            let qvs =
                gx.0.iter()
                    .map(|gx_i| (gx_i.clone() & vmax.clone()).count_ones())
                    .collect_vec();
            let j0 = nest.apply_distance_invariant(extra_zero_index + 1, &qvs);
            if j0 > 0 {
                if j0 == n {
                    return Err(true);
                }
                active.set(j0, true);
            }
        }
    }
    Ok(active)
}

struct ExtendStepper<'a> {
    g: Graph,
    dmax: usize,
    d: usize,
    dlow: usize,
    imin: usize,
    imax: usize,
    xorb: Vec<usize>,
    extender: &'a Extender,
}

impl<'a> ExtendStepper<'a> {
    fn print_leaves(self, ne: usize, rigid: bool, ecount: &mut [usize], data: &mut Vec<LevelData>) {
        for i in self.imin..self.imax {
            self.print_leaf(ne, rigid, ecount, data, i);
        }
    }

    fn print_leaf(
        &self,
        ne: usize,
        rigid: bool,
        ecount: &mut [usize],
        data: &mut Vec<LevelData>,
        i: usize,
    ) {
        let ExtendStepper {
            g,
            dmax,
            d,
            dlow,
            xorb,
            extender,
            ..
        } = self;
        let n = g.n();
        if !rigid && xorb[i] != i {
            return;
        }
        let x = data[n].xset(i);
        let xc = data[n].xcard(i);
        if xc == *dmax && (x & d) != 0 {
            return;
        }
        if (dlow & !x) != 0 {
            return;
        }
        if let Some(gx) = extender.accept2(
            g,
            x,
            xc > dmax + 1 || (xc == dmax + 1 && (x & d) == 0),
            &mut data[n],
        ) && (extender.connec_predicate)(&gx)
        {
            ecount[ne + xc] += 1;
            print!(
                "{}",
                if extender.canonise {
                    gx.canonise().to_graph6()
                } else {
                    gx.to_graph6()
                }
            );
        }
    }

    fn extend1(
        &self,
        ne: usize,
        rigid: bool,
        ecount: &mut [usize],
        data: &mut Vec<LevelData>,
        nodes: &mut Vec<usize>,
        splitlevel: &mut isize,
    ) {
        let imin = self.imin;
        let imax = self.imax;
        let n = self.g.n();
        let xs: Vec<usize> = (imin..imax).map(|i| data[n].xset(i)).collect_vec();
        let xcs: Vec<usize> = (imin..imax).map(|i| data[n].xcard(i)).collect_vec();
        for i in imin..imax {
            self.extend_one(ne, rigid, ecount, data, nodes, splitlevel, &xs, &xcs, i);
        }
    }

    fn extend_one(
        &self,
        ne: usize,
        rigid: bool,
        ecount: &mut [usize],
        data: &mut Vec<LevelData>,
        nodes: &mut Vec<usize>,
        splitlevel: &mut isize,
        xs: &Vec<usize>,
        xcs: &Vec<usize>,
        i: usize,
    ) {
        let ExtendStepper {
            g,
            dmax,
            d,
            dlow,
            xorb,
            extender,
            imin,
            ..
        } = self;
        let nx = g.n() + 1;
        if !rigid && xorb[i] != i {
            return;
        }
        let x = xs[i - imin];
        let xc = xcs[i - imin];
        if xc == *dmax && (x & d) != 0 {
            return;
        }
        if (dlow & !x) != 0 {
            return;
        }
        if nx as isize == *splitlevel {
            todo!();
        }
        if data[nx].edge_count != ne + xc || data[nx].dmax != xc {
            data[nx].xbnds(&extender.env, nx, ne + xc, xc);
        }
        let xlbx = data[nx].xlb;
        let xubx = data[nx].xub;
        if xlbx > xubx {
            return;
        }
        data[nx].lo = data[nx].xstart[xlbx];
        data[nx].hi = data[nx].xstart[xubx + 1];
        if let Some((gx, rigidx)) = extender.accept1(g, x, &mut data[nx])
            && (extender.connec_predicate)(&gx)
        {
            extender.genextend(
                gx,
                ne + xc,
                rigidx,
                xlbx,
                xubx,
                ecount,
                data,
                nodes,
                splitlevel,
            );
        }
    }
}

fn d_dlow(n: usize, deg: Vec<usize>, dmax: usize, dcrit: Option<usize>) -> (usize, usize) {
    let mut d: usize = 0;
    let mut dlow = 0;
    for i in 0..n {
        if deg[i] == dmax {
            d |= xbit(i);
        }
        if Some(true) == dcrit.map(|dcrit| dcrit == deg[i]) {
            dlow |= xbit(i);
        }
    }
    (d, dlow)
}

pub fn refinexx(
    g: &graph::Graph,
    partition: &mut Partition,
    active: &mut Active,
    goodret: bool,
    code: &mut isize,
) {
    let n = g.n();
    if n == 1 {
        *code = 1;
        return;
    }
    *code = 0;
    while !partition.is_discrete() && !active.is_empty() {
        let b = refine1(g, partition, active, goodret, code);
        if b {
            return;
        }
    }
}

pub fn refine1(
    g: &graph::Graph,
    partition: &mut Partition,
    active: &mut Active,
    goodret: bool,
    code: &mut isize,
) -> bool {
    let n = g.n();
    let (cells, splitter) = partition.splitter_cells_mut(active.pop().unwrap());
    if splitter.is_discrete() {
        let gptr = &g.0[splitter[0]];
        for mut cell in cells {
            if cell.len() == 1 {
                continue;
            }
            let i = cell.split_trivial(gptr);
            if i > 0 && i < cell.len() {
                active.push(i);
            }
        }
    } else {
        for mut cell in cells {
            if cell.len() == 1 {
                continue;
            }
            match cell.split_from_splitter_cell(&splitter, g) {
                SplitResult::Const(_bmin) => {
                    continue;
                }
                SplitResult::Split { cells_indices, .. } => {
                    for &c1 in &cells_indices[..(cells_indices.len() - 1)] {
                        if c1 != 0 {
                            active.push(cell.partition_index(c1));
                        }
                    }
                }
            }
        }
    }
    if partition.nest.get_ptn(n - 2) == 0 {
        if partition[n - 1] == n - 1 {
            *code = 1;
            if goodret {
                return true;
            }
        } else {
            *code = -1;
            return true;
        }
    } else {
        let mut i = n - 1;
        loop {
            if partition[i] == n - 1 {
                break;
            }
            i -= 1;
            if partition.nest.get_ptn(i) == 0 {
                *code = -1;
                return true;
            }
        }
    }
    false
}

/*****************************************************************************
*                                                                            *
*  refinex(g,lab,ptn,level,numcells,count,active,goodret,code,m,n) is a      *
*  custom version of refine() which can exit quickly if required.            *
*                                                                            *
*  Only use at level==0.                                                     *
*  goodret : whether to do an early return for code 1                        *
*  code := -1 for n-1 not max, 0 for maybe, 1 for definite                   *
*                                                                            *
*****************************************************************************/
pub fn refinex(
    g: &graph::Graph,
    partition: &mut Partition,
    active: &mut Set,
    goodret: bool,
    code: &mut isize,
) {
    let n = g.n();
    if n == 1 {
        *code = 1;
        return;
    }
    *code = 0;
    let mut lact = active.clone();
    while !partition.is_discrete() && !lact.is_zero() {
        let split1 = lact.takebit();
        let split2 = partition.cell_end(split1);
        let splitters = partition.get_splitters(split1);
        /* trivial splitting cell */
        if split1 == split2 {
            let gptr = &g.0[partition[split1]];
            let mut cells = partition.cells_mut();
            while let Some(mut cell) = cells.next() {
                if cell.len() == 1 {
                    continue;
                }
                let i = cell.split_trivial(gptr);
                if i > 0 && i < cell.len() {
                    lact.set(i, true);
                }
            }
        /* nontrivial splitting cell */
        } else {
            let mut cells = partition.cells_mut();
            while let Some(mut cell) = cells.next() {
                if cell.len() == 1 {
                    continue;
                }
                match cell.split_from_splitters_set(&splitters, g) {
                    SplitResult::Const(_bmin) => {
                        continue;
                    }
                    SplitResult::Split {
                        cells_indices,
                        cells_values,
                        ..
                    } => {
                        for ((c1, _), _) in
                            cells_indices.into_iter().tuple_windows().zip(cells_values)
                        {
                            if c1 != 0 {
                                lact.add_one(cell.partition_index(c1));
                            }
                        }
                    }
                }
            }
        }
        if partition.nest.get_ptn(n - 2) == 0 {
            if partition[n - 1] == n - 1 {
                *code = 1;
                if goodret {
                    return;
                }
            } else {
                *code = -1;
                return;
            }
        } else {
            let mut i = n - 1;
            loop {
                if partition[i] == n - 1 {
                    break;
                }
                i -= 1;
                if partition.nest.get_ptn(i) == 0 {
                    *code = -1;
                    return;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::nauty::{partition_nest::PartitionNest, u32_to_bitvec};
    use bitvec::{bitvec, order::Msb0, vec::BitVec};
    use itertools::assert_equal;
    use test_case::test_case;

    #[test_case(Graph::from_edges(7, &[(0, 5),(0, 6),(1, 6)]), &[1,2,3,4,5,0,6], &[1,1,1,1,0,1,0], 0, 2, u32_to_bitvec(2214592512, 7), false, 0, &[2,3,4,1,5,0,6], &[1,1,0,1,0,1,0], 3, 0; "F?AE?")]
    #[test_case(Graph::from_edges(6, &[(0, 5)]), &[1,2,3,4,5,0], &[1,1,1,0,1,0], 0, 2, u32_to_bitvec(2281701376, 6), false, 0, &[1,2,3,4,5,0], &[1,1,1,0,1,0], 2, 0; "E?A?")]
    #[test_case(Graph::from_edges(7, &[(0, 6)]), &[1,2,3,4,5,0,6], &[1,1,1,1,0,1,0], 0, 2, u32_to_bitvec(2214592512, 7), true, 0, &[1,2,3,4,5,0,6], &[1,1,1,1,0,1,0], 2, 0; "F??C?")]
    #[test_case(Graph::no_edge(3), &[2,1,0], &[1,1,0], 0, 1, u32_to_bitvec(2147483648, 3), false, 1, &[2,1,0], &[1,1,0], 1, 0)]
    #[test_case(Graph::no_edge(2), &[1,0], &[1, 0], 0, 1, u32_to_bitvec(2147483648, 2), false, 32767, &[1, 0], &[1,0], 1, 0)]
    #[allow(clippy::too_many_arguments)]
    fn test_refinex(
        g: graph::Graph,
        lab: &[usize],
        ptn: &[usize],
        level: usize,
        expected_numcells_before: usize,
        //count: &[usize],
        mut active: BitVec<usize, Msb0>,
        goodret: bool,
        mut code: isize,
        expected_lab: &[usize],
        expected_ptn: &[usize],
        expected_numcells_after: usize,
        expected_code: isize,
    ) {
        println!("{}", g.to_matrix());
        println!("{}", g.to_graph6());
        let nest = PartitionNest::new(lab.to_vec(), ptn.to_vec());
        let mut partition = Partition::new(nest, level);
        assert_eq!(partition.numcells(), expected_numcells_before);
        refinex(&g, &mut partition, &mut active, goodret, &mut code);
        let expected_nest = PartitionNest::new(expected_lab.to_vec(), expected_ptn.to_vec());
        let expected_partition = Partition::new(expected_nest, level);
        assert_eq!(partition, expected_partition);
        assert_eq!(partition.numcells(), expected_numcells_after);
        assert_eq!(code, expected_code);
    }

    #[test_case(Graph::from_edges(7, &[(0, 5),(0, 6),(1, 6)]), &[1,2,3,4,5,0,6], &[1,1,1,1,0,1,0], 0, 2, u32_to_bitvec(2214592512, 7), false, 0, &[2,3,4,1,5,0,6], &[1,1,0,1,0,1,0], 3, 0; "F?AE?")]
    #[test_case(Graph::from_edges(7, &[(0, 6)]), &[1,2,3,4,5,0,6], &[1,1,1,1,0,1,0], 0, 2, u32_to_bitvec(2214592512, 7), true, 0, &[1,2,3,4,5,0,6], &[1,1,1,1,0,1,0], 2, 0; "F??C?")]
    #[test_case(Graph::from_edges(6, &[(0, 5)]), &[1,2,3,4,5,0], &[1,1,1,0,1,0], 0, 2, u32_to_bitvec(2281701376, 6), false, 0, &[1,2,3,4,5,0], &[1,1,1,0,1,0], 2, 0; "E?A?")]
    #[test_case(Graph::no_edge(3), &[2,1,0], &[1,1,0], 0, 1, u32_to_bitvec(2147483648, 3), false, 1, &[2,1,0], &[1,1,0], 1, 0; "B?")]
    #[test_case(Graph::no_edge(2), &[1,0], &[1,0], 0, 1, u32_to_bitvec(2147483648, 2), false, 32767, &[1,0], &[1,0], 1, 0)]
    #[allow(clippy::too_many_arguments)]
    fn test_refinexx(
        g: graph::Graph,
        lab: &[usize],
        ptn: &[usize],
        level: usize,
        expected_numcells_before: usize,
        //count: &[usize],
        active: BitVec<usize, Msb0>,
        goodret: bool,
        mut code: isize,
        expected_lab: &[usize],
        expected_ptn: &[usize],
        expected_numcells_after: usize,
        expected_code: isize,
    ) {
        println!("{}", g.to_matrix());
        print!("{}", g.to_graph6());
        let nest = PartitionNest::new(lab.to_vec(), ptn.to_vec());
        let mut partition = Partition::new(nest, level);
        println!("{}", partition);
        assert_eq!(partition.numcells(), expected_numcells_before);
        let mut active = Active(active);
        refinexx(&g, &mut partition, &mut active, goodret, &mut code);
        let expected_nest = PartitionNest::new(expected_lab.to_vec(), expected_ptn.to_vec());
        let expected_partition = Partition::new(expected_nest, level);
        assert_eq!(partition, expected_partition);
        assert_eq!(partition.numcells(), expected_numcells_after);
        assert_eq!(code, expected_code);
    }

    #[test_case(Graph::from_edges(4, &[(0, 3)]), bitvec![usize, Msb0; 1, 0, 1, 0]; "CC")]
    fn test_distance_invariant_active(gx: Graph, expected_active: Set) {
        let mut nest = gx.degs_partition_nest();
        let active = distance_invariant_active(&gx, &mut nest).unwrap();
        assert_eq!(active, expected_active);
    }
}
