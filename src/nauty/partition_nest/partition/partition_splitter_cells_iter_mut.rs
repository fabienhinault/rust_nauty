use crate::nauty::partition_nest::partition::{Partition, cell_mut::CellMut};
use std::mem;

#[must_use = "iterators are lazy and do nothing unless consumed"]
pub struct PartitionSplitterCellsIterMut<'a> {
    lab_slice_before: &'a mut [usize],
    ptn_slice_before: &'a mut [usize],
    index_before: usize,
    lab_slice_after: &'a mut [usize],
    ptn_slice_after: &'a mut [usize],
    index_after: usize,
    level: usize,
}

impl<'a> PartitionSplitterCellsIterMut<'a> {
    pub fn new(partition: &'a mut Partition, i: usize) -> (Self, CellMut<'a>) {
        let end = partition.cell_end(i);
        let (lab_slice_before, lab_tail) = partition.nest.lab.split_at_mut(i);
        let (lab_slice_cell, lab_slice_after) = lab_tail.split_at_mut(end - i + 1);
        let (ptn_slice_before, ptn_tail) = partition.nest.ptn.split_at_mut(i);
        let (ptn_slice_cell, ptn_slice_after) = ptn_tail.split_at_mut(end - i + 1);
        assert_eq!(lab_slice_before.len(), ptn_slice_before.len());
        assert_eq!(lab_slice_after.len(), ptn_slice_after.len());
        (
            Self {
                lab_slice_before,
                ptn_slice_before,
                index_before: 0,
                lab_slice_after,
                ptn_slice_after,
                index_after: end,
                level: partition.level,
            },
            CellMut {
                level: partition.level,
                cell_lab: lab_slice_cell,
                cell_ptn: ptn_slice_cell,
                first_lab_index: i,
            },
        )
    }
}

impl<'a> Iterator for PartitionSplitterCellsIterMut<'a> {
    type Item = CellMut<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.lab_slice_before.is_empty() {
            if self.lab_slice_after.is_empty() {
                None
            } else {
                let len = cell_len(self.ptn_slice_after, self.level);
                let (lab_head, lab_tail) = mem::take(&mut self.lab_slice_after).split_at_mut(len);
                let (ptn_head, ptn_tail) = mem::take(&mut self.ptn_slice_after).split_at_mut(len);
                self.lab_slice_after = lab_tail;
                self.ptn_slice_after = ptn_tail;
                let index_after = self.index_after;
                self.index_after += len;
                assert_eq!(self.lab_slice_before.len(), self.ptn_slice_before.len());
                assert_eq!(self.lab_slice_after.len(), self.ptn_slice_after.len());
                Some(CellMut {
                    level: self.level,
                    cell_lab: lab_head,
                    cell_ptn: ptn_head,
                    first_lab_index: index_after,
                })
            }
        } else {
            let len = cell_len(self.ptn_slice_before, self.level);
            let (lab_head, lab_tail) = mem::take(&mut self.lab_slice_before).split_at_mut(len);
            let (ptn_head, ptn_tail) = mem::take(&mut self.ptn_slice_before).split_at_mut(len);
            self.lab_slice_before = lab_tail;
            self.ptn_slice_before = ptn_tail;
            let index_before = self.index_before;
            self.index_before += len;
            assert_eq!(self.lab_slice_before.len(), self.ptn_slice_before.len());
            assert_eq!(self.lab_slice_after.len(), self.ptn_slice_after.len());
            Some(CellMut {
                level: self.level,
                cell_lab: lab_head,
                cell_ptn: ptn_head,
                first_lab_index: index_before,
            })
        }
    }
}

fn cell_len(ptn_slice: &[usize], level: usize) -> usize {
    let mut len = 1;
    for ptn in ptn_slice.iter() {
        if *ptn > level {
            len += 1
        } else {
            break;
        }
    }
    len
}
