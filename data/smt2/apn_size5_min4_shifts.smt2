; benchmark generated from python API
(set-info :status unknown)
(declare-fun s_1 () (_ BitVec 8))
(declare-fun s_0 () (_ BitVec 8))
(declare-fun s_2 () (_ BitVec 8))
(declare-fun s_3 () (_ BitVec 8))
(declare-fun s_4 () (_ BitVec 8))
(assert
 (and (distinct s_0 s_1) true))
(assert
 (and (distinct s_0 s_2) true))
(assert
 (and (distinct s_0 s_3) true))
(assert
 (and (distinct s_0 s_4) true))
(assert
 (and (distinct s_1 s_2) true))
(assert
 (and (distinct s_1 s_3) true))
(assert
 (and (distinct s_1 s_4) true))
(assert
 (and (distinct s_2 s_3) true))
(assert
 (and (distinct s_2 s_4) true))
(assert
 (and (distinct s_3 s_4) true))
(assert
 (let (($x177 (and (and (distinct (bvxor s_3 s_4) (bvxor s_0 s_1)) true) (and (distinct (bvxor s_3 s_4) (bvxor s_0 s_2)) true) (and (distinct (bvxor s_3 s_4) (bvxor s_0 s_3)) true) (and (distinct (bvxor s_3 s_4) (bvxor s_0 s_4)) true) (and (distinct (bvxor s_3 s_4) (bvxor s_1 s_2)) true) (and (distinct (bvxor s_3 s_4) (bvxor s_1 s_3)) true) (and (distinct (bvxor s_3 s_4) (bvxor s_1 s_4)) true) (and (distinct (bvxor s_3 s_4) (bvxor s_2 s_3)) true) (and (distinct (bvxor s_3 s_4) (bvxor s_2 s_4)) true))))
(let ((?x178 (ite $x177 (_ bv1 8) (_ bv0 8))))
(let (($x166 (and (and (distinct (bvxor s_2 s_4) (bvxor s_0 s_1)) true) (and (distinct (bvxor s_2 s_4) (bvxor s_0 s_2)) true) (and (distinct (bvxor s_2 s_4) (bvxor s_0 s_3)) true) (and (distinct (bvxor s_2 s_4) (bvxor s_0 s_4)) true) (and (distinct (bvxor s_2 s_4) (bvxor s_1 s_2)) true) (and (distinct (bvxor s_2 s_4) (bvxor s_1 s_3)) true) (and (distinct (bvxor s_2 s_4) (bvxor s_1 s_4)) true) (and (distinct (bvxor s_2 s_4) (bvxor s_2 s_3)) true) (and (distinct (bvxor s_2 s_4) (bvxor s_3 s_4)) true))))
(let ((?x167 (ite $x166 (_ bv1 8) (_ bv0 8))))
(let (($x155 (and (and (distinct (bvxor s_2 s_3) (bvxor s_0 s_1)) true) (and (distinct (bvxor s_2 s_3) (bvxor s_0 s_2)) true) (and (distinct (bvxor s_2 s_3) (bvxor s_0 s_3)) true) (and (distinct (bvxor s_2 s_3) (bvxor s_0 s_4)) true) (and (distinct (bvxor s_2 s_3) (bvxor s_1 s_2)) true) (and (distinct (bvxor s_2 s_3) (bvxor s_1 s_3)) true) (and (distinct (bvxor s_2 s_3) (bvxor s_1 s_4)) true) (and (distinct (bvxor s_2 s_3) (bvxor s_2 s_4)) true) (and (distinct (bvxor s_2 s_3) (bvxor s_3 s_4)) true))))
(let ((?x156 (ite $x155 (_ bv1 8) (_ bv0 8))))
(let (($x144 (and (and (distinct (bvxor s_1 s_4) (bvxor s_0 s_1)) true) (and (distinct (bvxor s_1 s_4) (bvxor s_0 s_2)) true) (and (distinct (bvxor s_1 s_4) (bvxor s_0 s_3)) true) (and (distinct (bvxor s_1 s_4) (bvxor s_0 s_4)) true) (and (distinct (bvxor s_1 s_4) (bvxor s_1 s_2)) true) (and (distinct (bvxor s_1 s_4) (bvxor s_1 s_3)) true) (and (distinct (bvxor s_1 s_4) (bvxor s_2 s_3)) true) (and (distinct (bvxor s_1 s_4) (bvxor s_2 s_4)) true) (and (distinct (bvxor s_1 s_4) (bvxor s_3 s_4)) true))))
(let ((?x145 (ite $x144 (_ bv1 8) (_ bv0 8))))
(let (($x133 (and (and (distinct (bvxor s_1 s_3) (bvxor s_0 s_1)) true) (and (distinct (bvxor s_1 s_3) (bvxor s_0 s_2)) true) (and (distinct (bvxor s_1 s_3) (bvxor s_0 s_3)) true) (and (distinct (bvxor s_1 s_3) (bvxor s_0 s_4)) true) (and (distinct (bvxor s_1 s_3) (bvxor s_1 s_2)) true) (and (distinct (bvxor s_1 s_3) (bvxor s_1 s_4)) true) (and (distinct (bvxor s_1 s_3) (bvxor s_2 s_3)) true) (and (distinct (bvxor s_1 s_3) (bvxor s_2 s_4)) true) (and (distinct (bvxor s_1 s_3) (bvxor s_3 s_4)) true))))
(let ((?x134 (ite $x133 (_ bv1 8) (_ bv0 8))))
(let (($x122 (and (and (distinct (bvxor s_1 s_2) (bvxor s_0 s_1)) true) (and (distinct (bvxor s_1 s_2) (bvxor s_0 s_2)) true) (and (distinct (bvxor s_1 s_2) (bvxor s_0 s_3)) true) (and (distinct (bvxor s_1 s_2) (bvxor s_0 s_4)) true) (and (distinct (bvxor s_1 s_2) (bvxor s_1 s_3)) true) (and (distinct (bvxor s_1 s_2) (bvxor s_1 s_4)) true) (and (distinct (bvxor s_1 s_2) (bvxor s_2 s_3)) true) (and (distinct (bvxor s_1 s_2) (bvxor s_2 s_4)) true) (and (distinct (bvxor s_1 s_2) (bvxor s_3 s_4)) true))))
(let ((?x123 (ite $x122 (_ bv1 8) (_ bv0 8))))
(let (($x111 (and (and (distinct (bvxor s_0 s_4) (bvxor s_0 s_1)) true) (and (distinct (bvxor s_0 s_4) (bvxor s_0 s_2)) true) (and (distinct (bvxor s_0 s_4) (bvxor s_0 s_3)) true) (and (distinct (bvxor s_0 s_4) (bvxor s_1 s_2)) true) (and (distinct (bvxor s_0 s_4) (bvxor s_1 s_3)) true) (and (distinct (bvxor s_0 s_4) (bvxor s_1 s_4)) true) (and (distinct (bvxor s_0 s_4) (bvxor s_2 s_3)) true) (and (distinct (bvxor s_0 s_4) (bvxor s_2 s_4)) true) (and (distinct (bvxor s_0 s_4) (bvxor s_3 s_4)) true))))
(let ((?x112 (ite $x111 (_ bv1 8) (_ bv0 8))))
(let (($x100 (and (and (distinct (bvxor s_0 s_3) (bvxor s_0 s_1)) true) (and (distinct (bvxor s_0 s_3) (bvxor s_0 s_2)) true) (and (distinct (bvxor s_0 s_3) (bvxor s_0 s_4)) true) (and (distinct (bvxor s_0 s_3) (bvxor s_1 s_2)) true) (and (distinct (bvxor s_0 s_3) (bvxor s_1 s_3)) true) (and (distinct (bvxor s_0 s_3) (bvxor s_1 s_4)) true) (and (distinct (bvxor s_0 s_3) (bvxor s_2 s_3)) true) (and (distinct (bvxor s_0 s_3) (bvxor s_2 s_4)) true) (and (distinct (bvxor s_0 s_3) (bvxor s_3 s_4)) true))))
(let ((?x101 (ite $x100 (_ bv1 8) (_ bv0 8))))
(let (($x89 (and (and (distinct (bvxor s_0 s_2) (bvxor s_0 s_1)) true) (and (distinct (bvxor s_0 s_2) (bvxor s_0 s_3)) true) (and (distinct (bvxor s_0 s_2) (bvxor s_0 s_4)) true) (and (distinct (bvxor s_0 s_2) (bvxor s_1 s_2)) true) (and (distinct (bvxor s_0 s_2) (bvxor s_1 s_3)) true) (and (distinct (bvxor s_0 s_2) (bvxor s_1 s_4)) true) (and (distinct (bvxor s_0 s_2) (bvxor s_2 s_3)) true) (and (distinct (bvxor s_0 s_2) (bvxor s_2 s_4)) true) (and (distinct (bvxor s_0 s_2) (bvxor s_3 s_4)) true))))
(let ((?x90 (ite $x89 (_ bv1 8) (_ bv0 8))))
(let (($x76 (and (and (distinct (bvxor s_0 s_1) (bvxor s_0 s_2)) true) (and (distinct (bvxor s_0 s_1) (bvxor s_0 s_3)) true) (and (distinct (bvxor s_0 s_1) (bvxor s_0 s_4)) true) (and (distinct (bvxor s_0 s_1) (bvxor s_1 s_2)) true) (and (distinct (bvxor s_0 s_1) (bvxor s_1 s_3)) true) (and (distinct (bvxor s_0 s_1) (bvxor s_1 s_4)) true) (and (distinct (bvxor s_0 s_1) (bvxor s_2 s_3)) true) (and (distinct (bvxor s_0 s_1) (bvxor s_2 s_4)) true) (and (distinct (bvxor s_0 s_1) (bvxor s_3 s_4)) true))))
(let ((?x79 (ite $x76 (_ bv1 8) (_ bv0 8))))
(let ((?x184 (bvadd (bvadd (bvadd (bvadd (bvadd (bvadd (_ bv0 8) ?x79) ?x90) ?x101) ?x112) ?x123) ?x134)))
(let ((?x188 (bvadd (bvadd (bvadd (bvadd ?x184 ?x145) ?x156) ?x167) ?x178)))
(bvult ?x188 (_ bv4 8)))))))))))))))))))))))))
(check-sat)

(check-sat)
