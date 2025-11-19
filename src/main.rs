//拉压杆原理
//FN​(x+Δx)−FN​(x)+bΔx=0
fn balance_xdirection(f: &impl Fn(f64)->f64, x: f64, dx: f64, b: f64) -> f64 {
    f(x + dx) - f(x) + b * dx
}

//一介导运算
fn dfdx(f: &impl Fn(f64)->f64, x: f64, h: f64) -> f64 {
    (f(x + h) - f(x - h)) / (2.0 * h)
}
//二阶导运算
fn d2fdx2(f: &impl Fn(f64)->f64, x: f64, h: f64) -> f64 {
    (f(x + h) - 2.0 * f(x) + f(x - h)) / (h * h)
}

//平衡微分方程 FN,x​+b=0
fn balance_diff(f: &impl Fn(f64)->f64, x: f64, b: f64) -> f64 {
    dfdx(f, x, 1e-6) + b
}

//Δu=u(x+Δx)−u(x)
fn delta_u(u: &impl Fn(f64)->f64, x: f64, dx: f64) -> f64 {
    u(x + dx) - u(x)
}

//ε≈u,x
fn ε(u: &impl Fn(f64)->f64, x: f64) -> f64 {
    dfdx(u, x, 1e-6)
}

// σ=FN​/A
fn σ(f: &impl Fn(f64)->f64, x: f64, a: f64) -> f64 {
    f(x) / a
}

//σ=Eε
fn σ_relation(e: f64, eps: f64) -> f64 {
    e * eps
}

//FN​(L)=EAu,x​(L)
fn l_point_f(u: &impl Fn(f64)->f64, e: f64, a: f64, l: f64) -> f64 {
    e * a * ε(u, l)
}

//(EAu,x​),x ​+b=0
fn governing_eq(u: &impl Fn(f64)->f64, e: f64, a: f64, x: f64, b: f64) -> f64 {
    dfdx(&|s| e * a * ε(u, s), x, 1e-6) + b
}

//位移u（x）
fn u_exact(x: f64, e: f64, a: f64, b: f64, p: f64, l: f64) -> f64 {
    -b * x * x / (2.0 * e * a) + (p + b * l) * x / (e * a)
}

//最小势能原理
//积分函数
fn integrate<F>(f: F, a: f64, b: f64, n: usize) -> f64
where
    F: Fn(f64) -> f64,
{
    let dx = (b - a) / n as f64;
    let mut sum = 0.0;
    for i in 0..n {
        let x1 = a + i as f64 * dx;
        let x2 = x1 + dx;
        sum += 0.5 * (f(x1) + f(x2)) * dx; // 梯形面积
    }
    sum
}



//外力做功
fn w_ext(u: &impl Fn(f64)->f64, b: &impl Fn(f64)->f64, p: f64, l: f64) -> f64 {
    let point = p*u(l);
    let distributed = integrate(|x| u(x)*b(x), 0.0, l, 200);
    point + distributed
}
//内力做功
fn w_int(u: &impl Fn(f64)->f64, e: f64, a: f64, l: f64) -> f64 {
    integrate(|x| {
        let ux = ε(u, x);
        0.5 * e * a * ux * ux
    }, 0.0, l, 200)
}
// 总势能
fn pi(u: &impl Fn(f64)->f64, b: &impl Fn(f64)->f64, e: f64, a: f64, p: f64, l: f64) -> f64 {
    w_int(u, e, a, l) - w_ext(u, b, p, l)
}

// 变分δPi
fn delta_pi(
    u: &impl Fn(f64)->f64,
    du: &impl Fn(f64)->f64,
    b: &impl Fn(f64)->f64,
    e: f64, a: f64, p: f64, l: f64
) -> f64 {
    // ∫ EA u_x δu_x dx
    let term1 = integrate(|x| e*a * ε(u,x) * ε(du,x), 0.0, l, 200);
    // -δu(L)P
    let term2 = -du(l) * p;
    // -∫ δu b dx
    let term3 = -integrate(|x| du(x)*b(x), 0.0, l, 200);
    term1 + term2 + term3
}

fn main() {
    let e = 3.0e6;
    let a = 1.0;
    let l = 2.0;
    let p = 1000.0;
    let b0 = 500.0;

    // 位移函数 u(x)
    let u = |x: f64| u_exact(x, e, a, b0, p, l);
    let b = |_| b0;

    // 虚位移 δu（必须满足 δu(0)=0）
    let du = |x: f64| x * (l - x);

    println!("W_ext = {:.6e}", w_ext(&u, &b, p, l));
    println!("W_int = {:.6e}", w_int(&u, e, a, l));
    println!("Pi    = {:.6e}", pi(&u, &b, e, a, p, l));
    println!("δPi   = {:.6e}", delta_pi(&u, &du, &b, e, a, p, l));
}






// 伽辽金法后面内容
// use std::fmt;

// struct StiffnessMatrix2x2([[f64; 2]; 2]);

// impl fmt::Display for StiffnessMatrix2x2 {
//     fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
//         write!(
//             f,
//             "[[{:.2}, {:.2}],\n [{:.2}, {:.2}]]",
//             self.0[0][0], self.0[0][1],
//             self.0[1][0], self.0[1][1]
//         )
//     }
// }

// fn element_stiffness_2x2(ea: f64, l: f64) -> StiffnessMatrix2x2 {
//     let k11 = ea * l;
//     let k12 = ea * l * l;
//     let k22 = ea * l * l * l * 4.0 / 3.0;
//     StiffnessMatrix2x2([[k11, k12], [k12, k22]])
// }

// fn load_vector_2x2(p: f64, b: f64, l: f64) -> [f64; 2] {
//     [p * l + b * l * l / 2.0, p * l * l + b * l * l * l / 3.0]
// }

// fn ritz_quadratic(a: [f64; 2], l: f64) -> impl Fn(f64) -> f64 {
//     move |x| a[0] * (x / l) + a[1] * (x / l).powi(2)
// }

// struct StiffnessMatrix3x3([[f64; 3]; 3]);

// impl fmt::Display for StiffnessMatrix3x3 {
//     fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
//         write!(
//             f,
//             "[[{:.2}, {:.2}, {:.2}],\n [{:.2}, {:.2}, {:.2}],\n [{:.2}, {:.2}, {:.2}]]",
//             self.0[0][0], self.0[0][1], self.0[0][2],
//             self.0[1][0], self.0[1][1], self.0[1][2],
//             self.0[2][0], self.0[2][1], self.0[2][2]
//         )
//     }
// }

// fn element_stiffness_3x3(ea: f64, l: f64) -> StiffnessMatrix3x3 {
//     let l_half = l / 2.0;
//     let _k11 = ea / l_half;
//     let k12 = -ea / l_half;
//     let k22 = ea / l_half + ea / l_half;
//     let k23 = -ea / l_half;
//     let k33 = ea / l_half;
//     StiffnessMatrix3x3([
//         [1e9, 0.0, 0.0],
//         [k12, k22, k23],
//         [0.0, k23, k33],
//     ])
// }

// fn load_vector_3x3(p: f64, b: f64, l: f64) -> [f64; 3] {
//     let l_half = l / 2.0;
//     [0.0, b * l_half, p + b * l_half]
// }

// fn piecewise_quadratic(a: [f64; 3], l: f64) -> impl Fn(f64) -> f64 {
//     let l_half = l / 2.0;
//     move |x| {
//         if x <= l_half {
//             a[1] * (x / l_half) + a[2] * (x / l_half).powi(2)
//         } else {
//             a[2] * ((x - l_half) / l_half).powi(2) + a[0] * ((x - l_half) / l_half)
//         }
//     }
// }

// fn solve_2x2(k: [[f64; 2]; 2], f: [f64; 2]) -> [f64; 2] {
//     let det = k[0][0] * k[1][1] - k[0][1] * k[1][0];
//     let inv_k00 = k[1][1] / det;
//     let inv_k01 = -k[0][1] / det;
//     let inv_k10 = -k[1][0] / det;
//     let inv_k11 = k[0][0] / det;
//     [
//         inv_k00 * f[0] + inv_k01 * f[1],
//         inv_k10 * f[0] + inv_k11 * f[1],
//     ]
// }

// fn solve_3x3(k: [[f64; 3]; 3], f: [f64; 3]) -> [f64; 3] {
//     let mut a = [k[0], k[1], k[2]];
//     let mut b = [f[0], f[1], f[2]];

//     let factor = a[1][0] / a[0][0];
//     for j in 0..3 {
//         a[1][j] -= factor * a[0][j];
//     }
//     b[1] -= factor * b[0];

//     let factor = a[2][0] / a[0][0];
//     for j in 0..3 {
//         a[2][j] -= factor * a[0][j];
//     }
//     b[2] -= factor * b[0];

//     let factor = a[2][1] / a[1][1];
//     for j in 1..3 {
//         a[2][j] -= factor * a[1][j];
//     }
//     b[2] -= factor * b[1];

//     let x2 = b[2] / a[2][2];
//     let x1 = (b[1] - a[1][2] * x2) / a[1][1];
//     let x0 = (b[0] - a[0][1] * x1 - a[0][2] * x2) / a[0][0];
//     [x0, x1, x2]
// }

// fn main() {
//     let ea = 1000.0;
//     let p = 100.0;
//     let b = 50.0;
//     let l = 2.0;

//     let k_2x2 = element_stiffness_2x2(ea, l);
//     let f_2x2 = load_vector_2x2(p, b, l);
//     let a_2x2 = solve_2x2(k_2x2.0, f_2x2);
//     let disp_2x2 = ritz_quadratic(a_2x2, l);

//     println!("=== 二阶矩阵 ===");
//     println!("刚度矩阵:\n{}", k_2x2);
//     println!("荷载向量: {:?}", f_2x2);
//     println!("待定系数: {:?}", a_2x2);
//     println!("末端位移: {:.6} m\n", disp_2x2(l));

//     let k_3x3 = element_stiffness_3x3(ea, l);
//     let f_3x3 = load_vector_3x3(p, b, l);
//     let a_3x3 = solve_3x3(k_3x3.0, f_3x3);
//     let disp_3x3 = piecewise_quadratic(a_3x3, l);

//     println!("=== 三阶矩阵 ===");
//     println!("刚度矩阵:\n{}", k_3x3);
//     println!("荷载向量: {:?}", f_3x3);
//     println!("待定系数: {:?}", a_3x3);
//     println!("中点位移: {:.6} m", disp_3x3(l/2.0));
//     println!("末端位移: {:.6} m", disp_3x3(l));
// }


// --------------------------------------------------------------
//最终运算公式

// fn main (){
//     let l =1.0;
//     let ea =1.0;
//     let b=1.0;

//     let u=|x:f64|{
//         -b*x*x/(2.0*ea) + l*x/ea
//     };
//     let np =11;
//     let ne =np-1;
//     let dx = l/ne as f64;

//     let mut x = Vec::new();
//     for i in 0..= np-1{
//         x.push(i as f64 *dx);
//     }                           //x = 0.0:dx:L


//     let mut k = vec![vec![0.0_f64; np]; np]; // 刚度矩阵 K(np × np)
//     let mut f = vec![0.0_f64; np];           // 力向量 F(np)

//     for i in 0..ne{
//         let le =x[i+1]-x[i];
//         let ke = ea/le; // 刚度系数
        
//         k[i][i] +=  ke;
//         k[i][i+1] += -ke;
//         k[i+1][i] += -ke;
//         k[i+1][i+1] += ke;
//     }
//     // 体力
//     // println!("全局刚度矩阵 K:");
//     // for row in k {
//     //     println!("{:5.1?}", row);
//     // }

//     let xi = [ -1.0 / 3.0_f64.sqrt(),  1.0 / 3.0_f64.sqrt() ];
//     let w  = [1.0, 1.0];

//     let n1 = |ξ: f64| -> f64 { (1.0 - ξ) / 2.0 };
//     let n2 = |ξ: f64| -> f64 { (1.0 + ξ) / 2.0 };

//     for i in 0..ne {
//         let x1 = x[i];
//         let x2 = x[i + 1];

//         let le = x2 - x1;
//         let j = le / 2.0;     // Jacobian

//         for gp in 0..2 {
//             let ξ  = xi[gp];
//             let wi = w[gp];

//             // x 坐标的插值：x(ξ)
//             let x_gp = n1(ξ) * x1 + n2(ξ) * x2;

//             // 装配体力项
//             f[i]     += n1(ξ) * b * j * wi;
//             f[i + 1] += n2(ξ) * b * j * wi;
//         }
//     }

//     let fixed_node = 0;  
//     let fixed_value = 0.0;

//     for j in 0..np {
//         k[fixed_node][j] = 0.0;
//         k[j][fixed_node] = 0.0;
//     }

//     k[fixed_node][fixed_node] = 1.0;
//     f[fixed_node] = fixed_value;

    
//     // --------------------------------------
// //  使用 nalgebra 求解 K u = f
// // --------------------------------------
// use nalgebra::{DMatrix, DVector};

// let k_flat: Vec<f64> = k.iter().flat_map(|row| row.clone()).collect();
// let k_mat = DMatrix::from_row_slice(np, np, &k_flat);
// let f_vec = DVector::from_vec(f.clone());

// // LU 求解
// let u_vec = k_mat.lu().solve(&f_vec)
//     .expect("线性方程无法求解");

// println!("节点位移 u:");
// for i in 0..np {
//     println!("u({}) = {:.6e}", i, u_vec[i]);
// }


// // --------------------------------------
// //  使用 plotters 绘制位移曲线 u(x)
// // --------------------------------------
// use plotters::prelude::*;

// let root = BitMapBackend::new("displacement.png", (800, 600))
//     .into_drawing_area();

// root.fill(&WHITE).unwrap();

// let mut chart = ChartBuilder::on(&root)
//     .caption("位移曲线 u(x)", ("sans-serif", 30))
//     .margin(20)
//     .set_all_label_area_size(40)
//     .build_cartesian_2d(0.0..l,       // X 轴范围
//                         u_vec.min()..u_vec.max())  // Y 轴范围
//     .unwrap();

// // 绘制坐标轴
// chart.configure_mesh().draw().unwrap();

// // 绘制折线
// chart.draw_series(
//     LineSeries::new(
//         (0..np).map(|i| (x[i], u_vec[i])),
//         &BLUE,
//     )
// ).unwrap();

// println!("已生成图片: displacement.png");


// }





