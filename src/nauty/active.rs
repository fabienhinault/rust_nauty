use super::Set;
use crate::nauty::SetTrait;

pub struct Active(pub Set);

impl Active {
    pub fn pop(&mut self) -> Option<usize> {
        if self.is_empty() {
            None
        } else {
            Some(self.0.takebit())
        }
    }

    pub fn push(&mut self, i: usize) {
        self.0.add_one(i);
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_zero()
    }
}

impl Extend<usize> for Active {
    fn extend<T: IntoIterator<Item = usize>>(&mut self, iter: T) {
        for i in iter {
            self.push(i);
        }
    }
}
