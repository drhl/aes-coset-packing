; benchmark generated from python API
(set-info :status unknown)
(declare-fun b () (_ BitVec 8))
(declare-fun a () (_ BitVec 8))
(declare-fun f ((_ BitVec 8)) (_ BitVec 8))
(declare-fun v () (_ BitVec 8))
(declare-fun u () (_ BitVec 8))
(assert
 (and (distinct a b) true))
(assert
 (= (_ bv17 8) (bvxor (f (bvxor a (_ bv1 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv17 8) (bvxor (f (bvxor b (_ bv1 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv40 8) (bvxor (f (bvxor a (_ bv2 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv40 8) (bvxor (f (bvxor b (_ bv2 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv63 8) (bvxor (f (bvxor a (_ bv3 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv63 8) (bvxor (f (bvxor b (_ bv3 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv76 8) (bvxor (f (bvxor a (_ bv4 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv76 8) (bvxor (f (bvxor b (_ bv4 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv90 8) (bvxor (f (bvxor a (_ bv5 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv90 8) (bvxor (f (bvxor b (_ bv5 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv97 8) (bvxor (f (bvxor a (_ bv6 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv97 8) (bvxor (f (bvxor b (_ bv6 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv113 8) (bvxor (f (bvxor a (_ bv7 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv113 8) (bvxor (f (bvxor b (_ bv7 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv138 8) (bvxor (f (bvxor a (_ bv8 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv138 8) (bvxor (f (bvxor b (_ bv8 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv159 8) (bvxor (f (bvxor a (_ bv9 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv159 8) (bvxor (f (bvxor b (_ bv9 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv175 8) (bvxor (f (bvxor a (_ bv10 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv175 8) (bvxor (f (bvxor b (_ bv10 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv188 8) (bvxor (f (bvxor a (_ bv11 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv188 8) (bvxor (f (bvxor b (_ bv11 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv200 8) (bvxor (f (bvxor a (_ bv12 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv200 8) (bvxor (f (bvxor b (_ bv12 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv218 8) (bvxor (f (bvxor a (_ bv13 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv218 8) (bvxor (f (bvxor b (_ bv13 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv232 8) (bvxor (f (bvxor a (_ bv14 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv232 8) (bvxor (f (bvxor b (_ bv14 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (= (_ bv252 8) (bvxor (f (bvxor a (_ bv15 8))) (f (bvxor a (_ bv0 8))))))
(assert
 (= (_ bv252 8) (bvxor (f (bvxor b (_ bv15 8))) (f (bvxor b (_ bv0 8))))))
(assert
 (and (distinct u v) true))
(assert
 (or (= u (bvxor a (_ bv0 8))) (= u (bvxor a (_ bv1 8))) (= u (bvxor a (_ bv2 8))) (= u (bvxor a (_ bv3 8))) (= u (bvxor a (_ bv4 8))) (= u (bvxor a (_ bv5 8))) (= u (bvxor a (_ bv6 8))) (= u (bvxor a (_ bv7 8))) (= u (bvxor a (_ bv8 8))) (= u (bvxor a (_ bv9 8))) (= u (bvxor a (_ bv10 8))) (= u (bvxor a (_ bv11 8))) (= u (bvxor a (_ bv12 8))) (= u (bvxor a (_ bv13 8))) (= u (bvxor a (_ bv14 8))) (= u (bvxor a (_ bv15 8)))))
(assert
 (or (= u (bvxor b (_ bv0 8))) (= u (bvxor b (_ bv1 8))) (= u (bvxor b (_ bv2 8))) (= u (bvxor b (_ bv3 8))) (= u (bvxor b (_ bv4 8))) (= u (bvxor b (_ bv5 8))) (= u (bvxor b (_ bv6 8))) (= u (bvxor b (_ bv7 8))) (= u (bvxor b (_ bv8 8))) (= u (bvxor b (_ bv9 8))) (= u (bvxor b (_ bv10 8))) (= u (bvxor b (_ bv11 8))) (= u (bvxor b (_ bv12 8))) (= u (bvxor b (_ bv13 8))) (= u (bvxor b (_ bv14 8))) (= u (bvxor b (_ bv15 8)))))
(assert
 (or (= v (bvxor a (_ bv0 8))) (= v (bvxor a (_ bv1 8))) (= v (bvxor a (_ bv2 8))) (= v (bvxor a (_ bv3 8))) (= v (bvxor a (_ bv4 8))) (= v (bvxor a (_ bv5 8))) (= v (bvxor a (_ bv6 8))) (= v (bvxor a (_ bv7 8))) (= v (bvxor a (_ bv8 8))) (= v (bvxor a (_ bv9 8))) (= v (bvxor a (_ bv10 8))) (= v (bvxor a (_ bv11 8))) (= v (bvxor a (_ bv12 8))) (= v (bvxor a (_ bv13 8))) (= v (bvxor a (_ bv14 8))) (= v (bvxor a (_ bv15 8)))))
(assert
 (or (= v (bvxor b (_ bv0 8))) (= v (bvxor b (_ bv1 8))) (= v (bvxor b (_ bv2 8))) (= v (bvxor b (_ bv3 8))) (= v (bvxor b (_ bv4 8))) (= v (bvxor b (_ bv5 8))) (= v (bvxor b (_ bv6 8))) (= v (bvxor b (_ bv7 8))) (= v (bvxor b (_ bv8 8))) (= v (bvxor b (_ bv9 8))) (= v (bvxor b (_ bv10 8))) (= v (bvxor b (_ bv11 8))) (= v (bvxor b (_ bv12 8))) (= v (bvxor b (_ bv13 8))) (= v (bvxor b (_ bv14 8))) (= v (bvxor b (_ bv15 8)))))
(check-sat)

(check-sat)
