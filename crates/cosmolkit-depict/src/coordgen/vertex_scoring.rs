/*
 *
 * Copyright (c) 1996,1997
 * Silicon Graphics Computer Systems, Inc.
 *
 * Permission to use, copy, modify, distribute and sell this software
 * and its documentation for any purpose is hereby granted without fee,
 * provided that the above copyright notice appear in all copies and
 * that both that copyright notice and this permission notice appear
 * in supporting documentation.  Silicon Graphics makes no
 * representations about the suitability of this software for any
 * purpose.  It is provided "as is" without express or implied warranty.
 *
 *
 * Copyright (c) 1994
 * Hewlett-Packard Company
 *
 * Permission to use, copy, modify, distribute and sell this software
 * and its documentation for any purpose is hereby granted without fee,
 * provided that the above copyright notice appear in all copies and
 * that both that copyright notice and this permission notice appear
 * in supporting documentation.  Hewlett-Packard Company makes no
 * representations about the suitability of this software for any
 * purpose.  It is provided "as is" without express or implied warranty.
 *
 *
 */

//! Domain-private source-shaped vertex membership used only by macrocycle scoring.
//! SGI/HP original: GCC releases/gcc-2.95.3/libstdc++/stl/stl_tree.h.
//! Qualified against the pinned GCC14 native build; the invalid comparator is
//! deliberately retained. No claim is made for every STL/compiler build.
use super::polyomino::Vertex;
use std::num::NonZeroUsize;
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Link(NonZeroUsize);
const HEADER: Link = Link(NonZeroUsize::new(1).unwrap());
struct Node {
    value: Option<Vertex>,
    red: bool,
    parent: Option<Link>,
    left: Option<Link>,
    right: Option<Link>,
}
pub(super) struct UsedSubstituents {
    nodes: Vec<Node>,
}
impl UsedSubstituents {
    fn node(&self, i: Link) -> &Node {
        &self.nodes[i.0.get() - 1]
    }
    fn node_mut(&mut self, i: Link) -> &mut Node {
        &mut self.nodes[i.0.get() - 1]
    }
    fn value(&self, i: Link) -> Vertex {
        self.node(i).value.expect("source never reads header key")
    }
    fn root(&self) -> Option<Link> {
        self.node(HEADER).parent
    }
    pub fn new() -> Self {
        // SGI-STL✔️✔️: void _M_empty_initialize() {
        // SGI-STL✔️✔️:     _S_color(_M_header) = _S_rb_tree_red; // used to distinguish header from
        // SGI-STL✔️✔️:                                           // __root, in iterator.operator++
        // SGI-STL✔️✔️:     _M_root() = 0;
        // SGI-STL✔️✔️:     _M_leftmost() = _M_header;
        // SGI-STL✔️✔️:     _M_rightmost() = _M_header;
        // SGI-STL✔️✔️:   }
        // Behavior: header has no key; stable typed links replace pointer identity.
        // Cost: one header, amortized node allocation; logarithmic original walks.
        Self {
            nodes: vec![Node {
                value: None,
                red: true,
                parent: None,
                left: Some(HEADER),
                right: Some(HEADER),
            }],
        }
    }
    pub fn contains(&self, key: Vertex) -> bool {
        // SGI-STL✔️✔️: _Rb_tree<_Key,_Value,_KeyOfValue,_Compare,_Alloc>::find(const _Key& __k)
        // SGI-STL✔️✔️: {
        // SGI-STL✔️✔️:   _Link_type __y = _M_header;      // Last node which is not less than __k.
        // SGI-STL✔️✔️:   _Link_type __x = _M_root();      // Current node.
        // SGI-STL✔️✔️:
        // SGI-STL✔️✔️:   while (__x != 0)
        // SGI-STL✔️✔️:     if (!_M_key_compare(_S_key(__x), __k))
        // SGI-STL✔️✔️:       __y = __x, __x = _S_left(__x);
        // SGI-STL✔️✔️:     else
        // SGI-STL✔️✔️:       __x = _S_right(__x);
        // SGI-STL✔️✔️:
        // SGI-STL✔️✔️:   iterator __j = iterator(__y);
        // SGI-STL✔️✔️:   return (__j == end() || _M_key_compare(__k, _S_key(__j._M_node))) ?
        // SGI-STL✔️✔️:      end() : __j;
        // SGI-STL✔️✔️: }
        let mut y = HEADER;
        let mut x = self.root();
        while let Some(i) = x {
            if !self.value(i).source_less(key) {
                y = i;
                x = self.node(i).left;
            } else {
                x = self.node(i).right;
            }
        }
        y != HEADER && !key.source_less(self.value(y))
    }
    fn predecessor(&self, mut x: Link) -> Link {
        // SGI-STL✔️✔️: void _M_decrement()
        // SGI-STL✔️✔️:   {
        // SGI-STL✔️✔️:     if (_M_node->_M_color == _S_rb_tree_red &&
        // SGI-STL✔️✔️:         _M_node->_M_parent->_M_parent == _M_node)
        // SGI-STL✔️✔️:       _M_node = _M_node->_M_right;
        // SGI-STL✔️✔️:     else if (_M_node->_M_left != 0) {
        // SGI-STL✔️✔️:       _Base_ptr __y = _M_node->_M_left;
        // SGI-STL✔️✔️:       while (__y->_M_right != 0)
        // SGI-STL✔️✔️:         __y = __y->_M_right;
        // SGI-STL✔️✔️:       _M_node = __y;
        // SGI-STL✔️✔️:     }
        // SGI-STL✔️✔️:     else {
        // SGI-STL✔️✔️:       _Base_ptr __y = _M_node->_M_parent;
        // SGI-STL✔️✔️:       while (_M_node == __y->_M_left) {
        // SGI-STL✔️✔️:         _M_node = __y;
        // SGI-STL✔️✔️:         __y = __y->_M_parent;
        // SGI-STL✔️✔️:       }
        // SGI-STL✔️✔️:       _M_node = __y;
        // SGI-STL✔️✔️:     }
        // SGI-STL✔️✔️:   }
        let p = self.node(x).parent.unwrap();
        if self.node(x).red && self.node(p).parent == Some(x) {
            return self.node(x).right.unwrap();
        }
        if let Some(mut y) = self.node(x).left {
            while let Some(r) = self.node(y).right {
                y = r;
            }
            y
        } else {
            let mut y = p;
            while self.node(y).left == Some(x) {
                x = y;
                y = self.node(y).parent.unwrap();
            }
            y
        }
    }
    pub fn insert(&mut self, value: Vertex) -> bool {
        // SGI-STL✔️✔️:   ::insert_unique(const _Value& __v)
        // SGI-STL✔️✔️: {
        // SGI-STL✔️✔️:   _Link_type __y = _M_header;
        // SGI-STL✔️✔️:   _Link_type __x = _M_root();
        // SGI-STL✔️✔️:   bool __comp = true;
        // SGI-STL✔️✔️:   while (__x != 0) {
        // SGI-STL✔️✔️:     __y = __x;
        // SGI-STL✔️✔️:     __comp = _M_key_compare(_KeyOfValue()(__v), _S_key(__x));
        // SGI-STL✔️✔️:     __x = __comp ? _S_left(__x) : _S_right(__x);
        // SGI-STL✔️✔️:   }
        // SGI-STL✔️✔️:   iterator __j = iterator(__y);
        // SGI-STL✔️✔️:   if (__comp)
        // SGI-STL✔️✔️:     if (__j == begin())
        // SGI-STL✔️✔️:       return pair<iterator,bool>(_M_insert(__x, __y, __v), true);
        // SGI-STL✔️✔️:     else
        // SGI-STL✔️✔️:       --__j;
        // SGI-STL✔️✔️:   if (_M_key_compare(_S_key(__j._M_node), _KeyOfValue()(__v)))
        // SGI-STL✔️✔️:     return pair<iterator,bool>(_M_insert(__x, __y, __v), true);
        // SGI-STL✔️✔️:   return pair<iterator,bool>(__j, false);
        // SGI-STL✔️✔️: }
        let mut y = HEADER;
        let mut x = self.root();
        let mut comp = true;
        while let Some(i) = x {
            y = i;
            comp = value.source_less(self.value(i));
            x = if comp {
                self.node(i).left
            } else {
                self.node(i).right
            };
        }
        let mut j = y;
        if comp {
            if Some(j) == self.node(HEADER).left {
                self.link(x, y, value);
                return true;
            }
            j = self.predecessor(j);
        }
        if self.value(j).source_less(value) {
            self.link(x, y, value);
            true
        } else {
            false
        }
    }
    fn link(&mut self, x: Option<Link>, y: Link, value: Vertex) {
        // SGI-STL✔️✔️:   ::_M_insert(_Base_ptr __x_, _Base_ptr __y_, const _Value& __v)
        // SGI-STL✔️✔️: {
        // SGI-STL✔️✔️:   _Link_type __x = (_Link_type) __x_;
        // SGI-STL✔️✔️:   _Link_type __y = (_Link_type) __y_;
        // SGI-STL✔️✔️:   _Link_type __z;
        // SGI-STL✔️✔️:
        // SGI-STL✔️✔️:   if (__y == _M_header || __x != 0 ||
        // SGI-STL✔️✔️:       _M_key_compare(_KeyOfValue()(__v), _S_key(__y))) {
        // SGI-STL✔️✔️:     __z = _M_create_node(__v);
        // SGI-STL✔️✔️:     _S_left(__y) = __z;               // also makes _M_leftmost() = __z
        // SGI-STL✔️✔️:                                       //    when __y == _M_header
        // SGI-STL✔️✔️:     if (__y == _M_header) {
        // SGI-STL✔️✔️:       _M_root() = __z;
        // SGI-STL✔️✔️:       _M_rightmost() = __z;
        // SGI-STL✔️✔️:     }
        // SGI-STL✔️✔️:     else if (__y == _M_leftmost())
        // SGI-STL✔️✔️:       _M_leftmost() = __z;   // maintain _M_leftmost() pointing to min node
        // SGI-STL✔️✔️:   }
        // SGI-STL✔️✔️:   else {
        // SGI-STL✔️✔️:     __z = _M_create_node(__v);
        // SGI-STL✔️✔️:     _S_right(__y) = __z;
        // SGI-STL✔️✔️:     if (__y == _M_rightmost())
        // SGI-STL✔️✔️:       _M_rightmost() = __z;  // maintain _M_rightmost() pointing to max node
        // SGI-STL✔️✔️:   }
        // SGI-STL✔️✔️:   _S_parent(__z) = __y;
        // SGI-STL✔️✔️:   _S_left(__z) = 0;
        // SGI-STL✔️✔️:   _S_right(__z) = 0;
        // SGI-STL✔️✔️:   _Rb_tree_rebalance(__z, _M_header->_M_parent);
        // SGI-STL✔️✔️:   ++_M_node_count;
        // SGI-STL✔️✔️:   return iterator(__z);
        // SGI-STL✔️✔️: }
        let left = y == HEADER || x.is_some() || value.source_less(self.value(y));
        let z = Link(NonZeroUsize::new(self.nodes.len() + 1).unwrap());
        self.nodes.push(Node {
            value: Some(value),
            red: true,
            parent: Some(y),
            left: None,
            right: None,
        });
        if left {
            self.node_mut(y).left = Some(z);
            if y == HEADER {
                self.node_mut(HEADER).parent = Some(z);
                self.node_mut(HEADER).right = Some(z);
            } else if Some(y) == self.node(HEADER).left {
                self.node_mut(HEADER).left = Some(z);
            }
        } else {
            self.node_mut(y).right = Some(z);
            if Some(y) == self.node(HEADER).right {
                self.node_mut(HEADER).right = Some(z);
            }
        }
        self.rebalance(z);
    }
    fn rotate_left(&mut self, x: Link) {
        // SGI-STL✔️✔️: _Rb_tree_rotate_left(_Rb_tree_node_base* __x, _Rb_tree_node_base*& __root)
        // SGI-STL✔️✔️: {
        // SGI-STL✔️✔️:   _Rb_tree_node_base* __y = __x->_M_right;
        // SGI-STL✔️✔️:   __x->_M_right = __y->_M_left;
        // SGI-STL✔️✔️:   if (__y->_M_left !=0)
        // SGI-STL✔️✔️:     __y->_M_left->_M_parent = __x;
        // SGI-STL✔️✔️:   __y->_M_parent = __x->_M_parent;
        // SGI-STL✔️✔️:
        // SGI-STL✔️✔️:   if (__x == __root)
        // SGI-STL✔️✔️:     __root = __y;
        // SGI-STL✔️✔️:   else if (__x == __x->_M_parent->_M_left)
        // SGI-STL✔️✔️:     __x->_M_parent->_M_left = __y;
        // SGI-STL✔️✔️:   else
        // SGI-STL✔️✔️:     __x->_M_parent->_M_right = __y;
        // SGI-STL✔️✔️:   __y->_M_left = __x;
        // SGI-STL✔️✔️:   __x->_M_parent = __y;
        // SGI-STL✔️✔️: }
        let y = self.node(x).right.unwrap();
        let yl = self.node(y).left;
        self.node_mut(x).right = yl;
        if let Some(i) = yl {
            self.node_mut(i).parent = Some(x);
        }
        let p = self.node(x).parent;
        self.node_mut(y).parent = p;
        if Some(x) == self.root() {
            self.node_mut(HEADER).parent = Some(y);
        } else {
            let p = p.unwrap();
            if Some(x) == self.node(p).left {
                self.node_mut(p).left = Some(y);
            } else {
                self.node_mut(p).right = Some(y);
            }
        }
        self.node_mut(y).left = Some(x);
        self.node_mut(x).parent = Some(y);
    }
    fn rotate_right(&mut self, x: Link) {
        // SGI-STL✔️✔️: _Rb_tree_rotate_right(_Rb_tree_node_base* __x, _Rb_tree_node_base*& __root)
        // SGI-STL✔️✔️: {
        // SGI-STL✔️✔️:   _Rb_tree_node_base* __y = __x->_M_left;
        // SGI-STL✔️✔️:   __x->_M_left = __y->_M_right;
        // SGI-STL✔️✔️:   if (__y->_M_right != 0)
        // SGI-STL✔️✔️:     __y->_M_right->_M_parent = __x;
        // SGI-STL✔️✔️:   __y->_M_parent = __x->_M_parent;
        // SGI-STL✔️✔️:
        // SGI-STL✔️✔️:   if (__x == __root)
        // SGI-STL✔️✔️:     __root = __y;
        // SGI-STL✔️✔️:   else if (__x == __x->_M_parent->_M_right)
        // SGI-STL✔️✔️:     __x->_M_parent->_M_right = __y;
        // SGI-STL✔️✔️:   else
        // SGI-STL✔️✔️:     __x->_M_parent->_M_left = __y;
        // SGI-STL✔️✔️:   __y->_M_right = __x;
        // SGI-STL✔️✔️:   __x->_M_parent = __y;
        // SGI-STL✔️✔️: }
        let y = self.node(x).left.unwrap();
        let yr = self.node(y).right;
        self.node_mut(x).left = yr;
        if let Some(i) = yr {
            self.node_mut(i).parent = Some(x);
        }
        let p = self.node(x).parent;
        self.node_mut(y).parent = p;
        if Some(x) == self.root() {
            self.node_mut(HEADER).parent = Some(y);
        } else {
            let p = p.unwrap();
            if Some(x) == self.node(p).right {
                self.node_mut(p).right = Some(y);
            } else {
                self.node_mut(p).left = Some(y);
            }
        }
        self.node_mut(y).right = Some(x);
        self.node_mut(x).parent = Some(y);
    }
    fn rebalance(&mut self, mut x: Link) {
        // SGI-STL✔️✔️: _Rb_tree_rebalance(_Rb_tree_node_base* __x, _Rb_tree_node_base*& __root)
        // SGI-STL✔️✔️: {
        // SGI-STL✔️✔️:   __x->_M_color = _S_rb_tree_red;
        // SGI-STL✔️✔️:   while (__x != __root && __x->_M_parent->_M_color == _S_rb_tree_red) {
        // SGI-STL✔️✔️:     if (__x->_M_parent == __x->_M_parent->_M_parent->_M_left) {
        // SGI-STL✔️✔️:       _Rb_tree_node_base* __y = __x->_M_parent->_M_parent->_M_right;
        // SGI-STL✔️✔️:       if (__y && __y->_M_color == _S_rb_tree_red) {
        // SGI-STL✔️✔️:         __x->_M_parent->_M_color = _S_rb_tree_black;
        // SGI-STL✔️✔️:         __y->_M_color = _S_rb_tree_black;
        // SGI-STL✔️✔️:         __x->_M_parent->_M_parent->_M_color = _S_rb_tree_red;
        // SGI-STL✔️✔️:         __x = __x->_M_parent->_M_parent;
        // SGI-STL✔️✔️:       }
        // SGI-STL✔️✔️:       else {
        // SGI-STL✔️✔️:         if (__x == __x->_M_parent->_M_right) {
        // SGI-STL✔️✔️:           __x = __x->_M_parent;
        // SGI-STL✔️✔️:           _Rb_tree_rotate_left(__x, __root);
        // SGI-STL✔️✔️:         }
        // SGI-STL✔️✔️:         __x->_M_parent->_M_color = _S_rb_tree_black;
        // SGI-STL✔️✔️:         __x->_M_parent->_M_parent->_M_color = _S_rb_tree_red;
        // SGI-STL✔️✔️:         _Rb_tree_rotate_right(__x->_M_parent->_M_parent, __root);
        // SGI-STL✔️✔️:       }
        // SGI-STL✔️✔️:     }
        // SGI-STL✔️✔️:     else {
        // SGI-STL✔️✔️:       _Rb_tree_node_base* __y = __x->_M_parent->_M_parent->_M_left;
        // SGI-STL✔️✔️:       if (__y && __y->_M_color == _S_rb_tree_red) {
        // SGI-STL✔️✔️:         __x->_M_parent->_M_color = _S_rb_tree_black;
        // SGI-STL✔️✔️:         __y->_M_color = _S_rb_tree_black;
        // SGI-STL✔️✔️:         __x->_M_parent->_M_parent->_M_color = _S_rb_tree_red;
        // SGI-STL✔️✔️:         __x = __x->_M_parent->_M_parent;
        // SGI-STL✔️✔️:       }
        // SGI-STL✔️✔️:       else {
        // SGI-STL✔️✔️:         if (__x == __x->_M_parent->_M_left) {
        // SGI-STL✔️✔️:           __x = __x->_M_parent;
        // SGI-STL✔️✔️:           _Rb_tree_rotate_right(__x, __root);
        // SGI-STL✔️✔️:         }
        // SGI-STL✔️✔️:         __x->_M_parent->_M_color = _S_rb_tree_black;
        // SGI-STL✔️✔️:         __x->_M_parent->_M_parent->_M_color = _S_rb_tree_red;
        // SGI-STL✔️✔️:         _Rb_tree_rotate_left(__x->_M_parent->_M_parent, __root);
        // SGI-STL✔️✔️:       }
        // SGI-STL✔️✔️:     }
        // SGI-STL✔️✔️:   }
        // SGI-STL✔️✔️:   __root->_M_color = _S_rb_tree_black;
        // SGI-STL✔️✔️: }
        self.node_mut(x).red = true;
        while Some(x) != self.root() && self.node(self.node(x).parent.unwrap()).red {
            let p = self.node(x).parent.unwrap();
            let gp = self.node(p).parent.unwrap();
            if Some(p) == self.node(gp).left {
                let y = self.node(gp).right;
                if y.is_some_and(|i| self.node(i).red) {
                    self.node_mut(p).red = false;
                    self.node_mut(y.unwrap()).red = false;
                    self.node_mut(gp).red = true;
                    x = gp;
                } else {
                    if Some(x) == self.node(p).right {
                        x = p;
                        self.rotate_left(x);
                    }
                    let p = self.node(x).parent.unwrap();
                    let gp = self.node(p).parent.unwrap();
                    self.node_mut(p).red = false;
                    self.node_mut(gp).red = true;
                    self.rotate_right(gp);
                }
            } else {
                let y = self.node(gp).left;
                if y.is_some_and(|i| self.node(i).red) {
                    self.node_mut(p).red = false;
                    self.node_mut(y.unwrap()).red = false;
                    self.node_mut(gp).red = true;
                    x = gp;
                } else {
                    if Some(x) == self.node(p).left {
                        x = p;
                        self.rotate_right(x);
                    }
                    let p = self.node(x).parent.unwrap();
                    let gp = self.node(p).parent.unwrap();
                    self.node_mut(p).red = false;
                    self.node_mut(gp).red = true;
                    self.rotate_left(gp);
                }
            }
        }
        let root = self.root().unwrap();
        self.node_mut(root).red = false;
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reachable_substituent_order_preserves_invalid_comparator_lookup() {
        let a = Vertex::new(0, 0, -1);
        let b = Vertex::new(0, 1, -2);
        let c = Vertex::new(1, 2, -2);
        let d = Vertex::new(1, 1, -1);
        let mut set = UsedSubstituents::new();
        let mut found = Vec::new();
        let mut inserted = Vec::new();
        for v in [a, a, b, c, c, d] {
            found.push(set.contains(v));
            inserted.push(set.insert(v));
        }
        assert_eq!(found, [false, true, false, false, true, false]);
        assert_eq!(inserted, [true, false, true, true, false, true]);
        assert_eq!(set.nodes.len(), 5);
        assert!(!set.contains(d));
        assert_eq!(set.value(set.root().unwrap()), c);
    }
    #[test]
    fn mirrored_single_and_double_rotations() {
        for order in [[0, 1, 2], [2, 1, 0], [0, 2, 1], [2, 0, 1]] {
            let mut set = UsedSubstituents::new();
            for n in order {
                assert!(set.insert(Vertex::new(n, n, n)));
            }
            let root = set.root().unwrap();
            assert_eq!(set.value(root).x, 1);
            assert!(!set.node(root).red);
            assert_eq!(set.value(set.node(root).left.unwrap()).x, 0);
            assert_eq!(set.value(set.node(root).right.unwrap()).x, 2);
            for n in 0..3 {
                assert!(set.contains(Vertex::new(n, n, n)));
            }
        }
    }
}
