import itertools
import random
import unittest
from fractions import Fraction as F
from math import prod
from product_grid import orthant_zeta, upper_tail

def direct(shape, data, reverse):
    indices=list(itertools.product(*(range(n) for n in shape)))
    return [sum(v for x,v in zip(indices,data)
                if all((x[a]>=t[a] if a in reverse else x[a]<=t[a])
                       for a in range(len(shape))))
            for t in indices]

class TestGrid(unittest.TestCase):
    def test_exhaustive(self):
        # All 3^6 data tables, all four orthants on a non-square grid.
        for data in itertools.product((-1,0,2), repeat=6):
            for reverse in [(),(0,),(1,),(0,1)]:
                self.assertEqual(orthant_zeta((2,3),data,reverse),
                                 direct((2,3),data,reverse))

    def test_rational(self):
        rng = random.Random(20261221)
        for _ in range(300):
            shape=tuple(rng.randrange(1,5) for _ in range(rng.randrange(5)))
            reverse=tuple(j for j in range(len(shape)) if rng.randrange(2))
            data=[F(rng.randrange(-7,8),rng.randrange(1,8))
                  for _ in range(prod(shape))]
            self.assertEqual(orthant_zeta(shape,data,reverse),
                             direct(shape,data,reverse))

    def test_tail(self):
        rng = random.Random(8571)
        for _ in range(1600):
            entries=[(F(rng.randrange(-9,7),rng.randrange(1,5)),
                      F(rng.randrange(8),12))
                     for _ in range(rng.randrange(10))]
            # Expand each mass as twelfths and sort indivisible microtokens.
            tokens=sorted([v for v,w in entries for _ in range(int(12*w))],
                          reverse=True)
            k=rng.randrange(len(tokens)+1)
            out=upper_tail(entries,F(k,12))
            self.assertEqual(out.mass,F(k,12))
            self.assertEqual(out.score_integral,sum(tokens[:k],F(0))/12)
            if not k:
                self.assertIsNone(out.cutoff)
                continue
            v=tokens[k-1]
            self.assertEqual(out.cutoff,v)
            self.assertEqual(out.cutoff_group_mass,F(tokens.count(v),12))
            self.assertEqual(out.cutoff_group_take,
                             F(tokens[:k].count(v),tokens.count(v)))
        # Exact tie fraction even when input and requested denominators differ.
        self.assertEqual(upper_tail([(2,F(1,7)),(2,F(1,11)),(1,1)],F(1,9))
                         .cutoff_group_take,F(77,162))

    def test_scaling(self):
        shape=(80,70,40)
        data=orthant_zeta(shape,itertools.repeat(1,prod(shape)),(0,2))
        for x,y,z in [(0,0,0),(79,69,39),(23,45,11)]:
            self.assertEqual(data[(x*70+y)*40+z],(80-x)*(y+1)*(40-z))

    def test_validation(self):
        self.assertEqual(orthant_zeta((),[F(1,3)]),[F(1,3)])
        for shape,data,rev in [((0,),[],()),((2,),[1],()),((1,),[0],(1,))]:
            with self.assertRaises(ValueError): orthant_zeta(shape,data,rev)
        for entries,mass in [([(2,-1)],0), ([(2,1)],2), ([], -1)]:
            with self.assertRaises(ValueError): upper_tail(entries,mass)
        with self.assertRaises(TypeError): orthant_zeta((1,),[1.0])

if __name__ == '__main__': unittest.main()
