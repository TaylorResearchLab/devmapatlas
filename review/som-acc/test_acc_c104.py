"""Small deterministic fixtures for the C104 ACC grouping rule."""
import unittest
import numpy as np
from acc_c104 import adjacency,group

class GroupingTests(unittest.TestCase):
    def test_edges_do_not_wrap_or_use_diagonals(self):
        self.assertEqual(adjacency(2),[(0,1),(0,2),(1,3),(2,3)])
        groups,_,_=group(np.array([[0.],[50.],[100.],[0.]]),
            np.array([1,0,0,4]),side=2)
        self.assertIn((0,),groups)
        self.assertIn((3,),groups)
    def test_adjacent_sparse_node_can_join(self):
        groups,_,steps=group(np.array([[0.],[1.],[30.],[31.]]),
            np.array([2,4,6,6]),side=2)
        self.assertIn((0,1),groups)
        self.assertEqual(len(steps),1)
        self.assertIn((2,),groups)
        self.assertIn((3,),groups)
    def test_complete_linkage_blocks_chaining(self):
        groups,_,_=group(np.array([[0.],[1.],[2.],[20.],[30.],[40.],[50.],[60.],[70.]]),
            np.array([1,1,1,0,0,0,0,0,0]),side=3)
        self.assertEqual(sorted(groups),[(0,1),(2,)])
    def test_protected_tile_never_merges(self):
        groups,_,steps=group(np.array([[0.],[0.],[10.],[10.]]),
            np.array([2,2,2,2]),side=2,quantile=1,protected=(0,))
        self.assertIn((0,),groups)
        self.assertTrue(all(0 not in m["left"]+m["right"] for m in steps))

    def test_neither_supported_group_merges(self):
        groups,_,_=group(np.zeros((4,1)),np.array([5,5,5,5]),side=2)
        self.assertEqual(groups,[(0,),(1,),(2,),(3,)])

if __name__=="__main__":
    unittest.main()
