use crate::shape::shape_base::*;

pub struct Tet4;

impl Shape3D for Tet4 {
    fn num_quad(&self) -> usize {
        4
    }
    fn w(&self) -> Vec<f64> {
        vec![1.0 / 24.0, 1.0 / 24.0, 1.0 / 24.0, 1.0 / 24.0]
    }
    fn a(&self) -> Vec<f64> {
        // 4-point Hammer rule: permutations of (0.58541020, 0.13819660, 0.13819660)
        // barycentric (L0,L1,L2,L3) with N = [1-a-b-c, a, b, c]
        let alpha = 0.58541020;
        let beta = 0.13819660;
        vec![beta, alpha, beta, beta]
    }
    fn b(&self) -> Vec<f64> {
        let alpha = 0.58541020;
        let beta = 0.13819660;
        vec![beta, beta, alpha, beta]
    }
    fn c(&self) -> Vec<f64> {
        let alpha = 0.58541020;
        let beta = 0.13819660;
        vec![beta, beta, beta, alpha]
    }

    fn num_node(&self) -> usize {
        4
    }
    fn eval(&self, a: f64, b: f64, c: f64) -> Vec<f64> {
        vec![
            1.0 - a - b - c,
            a,
            b,
            c
        ]
    }
    fn grad(&self, _a: f64, _b: f64, _c: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let dn_da = vec![
            -1.0,
            1.0,
            0.0,
            0.0
        ];
        let dn_db = vec![
            -1.0,
            0.0,
            1.0,
            0.0
        ];
        let dn_dc = vec![
            -1.0,
            0.0,
            0.0,
            1.0
        ];
        (dn_da, dn_db, dn_dc)
    }
}
