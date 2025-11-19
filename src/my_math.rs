pub fn derivative<F>(f: F, x: f64, h: f64) -> f64
where
    F: Fn(f64) -> f64,
{
    (f(x + h) - f(x - h)) / (2.0 * h)
}

fn second_derivative<F>(f: F, x: f64, h: f64) -> f64
where
    F: Fn(f64) -> f64,
{
    (f(x + h) - 2.0 * f(x) + f(x - h)) / (h * h)
}

fn main() {
    let f = |x: f64| (-x * x).exp();
    let h = 1e-5;

    let df = derivative(&f, 1.0, h);
    let d2f = second_derivative(&f, 1.0, h);

    println!("f'(1.0) = {:.10}", df);
    println!("f''(1.0) = {:.10}", d2f);
}
