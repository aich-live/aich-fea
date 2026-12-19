// Initial-force matrices in member axes.
// Compression is negative in both formulations.
use super::Matrix;

pub(super) fn chord(k: &mut Matrix, l: f64, n: f64) {
    for i in [1, 2] {
        let j = i + 6;
        k[i][i] += n / l;
        k[j][j] += n / l;
        k[i][j] -= n / l;
        k[j][i] -= n / l;
    }
}

// Integral of the initial force times the displacement gradient products.
pub(super) fn geometric(k: &mut Matrix, l: f64, n: f64, polar: f64) {
    let scale = n / l;
    for (i, c) in [(0, 1.), (3, polar)] {
        for j in [i, i + 6] {
            k[j][j] += scale * c;
            k[j][2 * i + 6 - j] -= scale * c;
        }
    }
    for (ids, h) in [([1, 5, 7, 11], l), ([2, 4, 8, 10], -l)] {
        let b = h / 10.;
        let c = l * l / 30.;
        let block = [
            [1.2, b, -1.2, b],
            [b, 4. * c, -b, -c],
            [-1.2, -b, 1.2, -b],
            [b, -c, -b, 4. * c],
        ];
        for (i, row) in ids.into_iter().zip(block) {
            for (j, v) in ids.into_iter().zip(row) {
                k[i][j] += scale * v;
            }
        }
    }
}
