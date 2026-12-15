//! Surfaces of constant value of a field on a lattice.
//!
//! [`isosurface`] makes a triangle [`Mesh`] from the values of a
//! [`Volume`]. The method is marching tetrahedra. Each cell of the lattice
//! is a cube with eight points of the lattice at its corners. The method
//! divides each cube into six tetrahedra that share the diagonal from the
//! lowest corner to the highest corner. Inside a tetrahedron, the method
//! interpolates the field linearly, so the surface in a tetrahedron is one
//! flat triangle or one flat quadrilateral.
//!
//! Adjacent cubes divide their shared face along the same diagonal.
//! Therefore the triangles of adjacent cubes meet at their edges, and the
//! mesh has no holes inside the box of the lattice.

use std::collections::HashMap;
use std::io::{self, Write};

use thiserror::Error;

use crate::{Direction, Point3, Vec3, Volume};

/// The orders in which a path from the lowest corner of a cube to the
/// highest corner goes along the axes. Each order gives one tetrahedron.
const AXIS_ORDERS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

/// The reason that [`isosurface`] cannot make a surface.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum IsosurfaceError {
    /// The level is not a finite number.
    #[error("the level {level} is not a finite number")]
    Level { level: f64 },
    /// The volume does not have a value for each point of its lattice.
    #[error("the volume has {values} values for {points} points")]
    Incomplete { values: usize, points: usize },
    /// A value of the volume is not a finite number.
    #[error("the value at position {position} of the volume is not a finite number")]
    NotFinite { position: usize },
}

/// A surface made of triangles.
///
/// Each vertex has a position and a normal. A triangle is three indices
/// into the vertices. The vertices of a triangle are in counter-clockwise
/// order when you look at the front of the triangle. The front and the
/// normals point to the side of the lower values of the field.
#[derive(Debug, Clone, PartialEq)]
pub struct Mesh {
    vertices: Vec<Point3>,
    normals: Vec<Direction>,
    triangles: Vec<[usize; 3]>,
}

impl Mesh {
    /// Returns the positions of the vertices, in ångströms.
    pub fn vertices(&self) -> &[Point3] {
        &self.vertices
    }

    /// Returns the normal at each vertex, in the order of
    /// [`vertices`](Self::vertices).
    pub fn normals(&self) -> &[Direction] {
        &self.normals
    }

    /// Returns the triangles. Each triangle is three indices into
    /// [`vertices`](Self::vertices).
    pub fn triangles(&self) -> &[[usize; 3]] {
        &self.triangles
    }

    /// Returns `true` if the mesh has no triangles.
    pub fn is_empty(&self) -> bool {
        self.triangles.is_empty()
    }

    /// Writes the mesh to `writer` in the Wavefront OBJ format. Most 3D
    /// viewers and modelling programs read this format. The positions are
    /// in ångströms.
    ///
    /// # Errors
    ///
    /// Returns the error of `writer`.
    pub fn write_obj<W: Write>(&self, mut writer: W) -> io::Result<()> {
        writeln!(writer, "# Isosurface. Lengths in ångströms.")?;
        self.vertices.iter().try_for_each(|vertex| {
            let [x, y, z]: [f64; 3] = (*vertex).into();
            writeln!(writer, "v {x:.5} {y:.5} {z:.5}")
        })?;
        self.normals.iter().try_for_each(|normal| {
            let [x, y, z]: [f64; 3] = normal.vector().into();
            writeln!(writer, "vn {x:.5} {y:.5} {z:.5}")
        })?;
        // OBJ indices start at 1.
        self.triangles.iter().try_for_each(|triangle| {
            let [a, b, c] = triangle.map(|index| index + 1);
            writeln!(writer, "f {a}//{a} {b}//{b} {c}//{c}")
        })?;
        writer.flush()
    }
}

/// Returns the surface where the field of `volume` has the value `level`.
///
/// A point of the lattice is inside the surface if its value is larger
/// than `level`. The normals point out of the surface. For the electron
/// density, a level of 0.002 electrons per cubic bohr gives the usual
/// surface of a molecule. For the negative part of an orbital, make a
/// volume of the negated orbital.
///
/// The surface is closed if the values on the faces of the box of the
/// lattice are not larger than `level`. If they are, the surface stops at
/// the faces of the box and has holes there.
///
/// ```
/// use mm_space::{Lattice, Point3, Volume, isosurface};
///
/// // A sphere with a radius of 1 Å.
/// let lattice = Lattice::around([Point3::ORIGIN], 1.5, 0.25).unwrap();
/// let volume = Volume::of(lattice, |point| -point.distance(Point3::ORIGIN));
/// let sphere = isosurface(&volume, -1.0).unwrap();
/// assert!(sphere.vertices().iter().all(|v| (v.distance(Point3::ORIGIN) - 1.0).abs() < 0.05));
/// ```
///
/// # Errors
///
/// Returns [`IsosurfaceError`] if:
///
/// - `level` is not finite;
/// - `volume` does not have a value for each point of its lattice;
/// - a value of `volume` is not finite.
pub fn isosurface(volume: &Volume, level: f64) -> Result<Mesh, IsosurfaceError> {
    if !level.is_finite() {
        return Err(IsosurfaceError::Level { level });
    }
    let points = volume.lattice().len();
    let values = volume.values();
    if values.len() != points {
        return Err(IsosurfaceError::Incomplete {
            values: values.len(),
            points,
        });
    }
    if let Some(position) = values.iter().position(|value| !value.is_finite()) {
        return Err(IsosurfaceError::NotFinite { position });
    }
    let mut builder = Builder {
        volume,
        level,
        mesh: Mesh {
            vertices: Vec::new(),
            normals: Vec::new(),
            triangles: Vec::new(),
        },
        on_edge: HashMap::new(),
    };
    let [nx, ny, nz] = volume.lattice().counts();
    // A cube needs two points along each axis.
    let cubes = (0..nx.saturating_sub(1)).flat_map(|x| {
        (0..ny.saturating_sub(1))
            .flat_map(move |y| (0..nz.saturating_sub(1)).map(move |z| [x, y, z]))
    });
    for cube in cubes {
        for order in AXIS_ORDERS {
            builder.tetrahedron(cube, order);
        }
    }
    Ok(builder.mesh)
}

/// The state of [`isosurface`] while it makes a mesh.
struct Builder<'a> {
    volume: &'a Volume,
    level: f64,
    mesh: Mesh,
    /// The vertex on each edge between two points of the lattice. The key
    /// is the positions of the two points, the lower first. Adjacent
    /// tetrahedra share these vertices.
    on_edge: HashMap<(usize, usize), usize>,
}

impl Builder<'_> {
    /// Returns the position of the point with `index` and its value.
    fn at(&self, index: [usize; 3]) -> (usize, f64) {
        let position = self
            .volume
            .lattice()
            .position(index)
            .expect("the corners of a cube are points of the lattice");
        (position, self.volume.values()[position])
    }

    /// Adds the part of the surface in one tetrahedron of `cube`. `order`
    /// is the order of the axes along the path from the lowest corner of
    /// the cube to the highest corner.
    fn tetrahedron(&mut self, cube: [usize; 3], order: [usize; 3]) {
        let corners = [0, 1, 2, 3].map(|steps| {
            let mut index = cube;
            order[..steps].iter().for_each(|&axis| index[axis] += 1);
            index
        });
        let values = corners.map(|corner| self.at(corner).1);
        let inside = values.map(|value| value > self.level);
        let (inner, outer): (Vec<usize>, Vec<usize>) = (0..4).partition(|&k| inside[k]);
        // The field is linear in the tetrahedron. Each step of the path is
        // along one axis, so each step gives one component of the gradient.
        let spacing = self.volume.lattice().spacing();
        let mut gradient = [0.0; 3];
        order
            .iter()
            .zip(values.windows(2))
            .for_each(|(&axis, pair)| gradient[axis] = (pair[1] - pair[0]) / spacing);
        let outward = -Vec3::from(gradient);
        // Each vertex of a triangle is on the edge between two corners of
        // the tetrahedron, one inside and one outside.
        let triangles: Vec<[(usize, usize); 3]> = match (inner.as_slice(), outer.as_slice()) {
            (&[one], &[p, q, r]) => vec![[(one, p), (one, q), (one, r)]],
            (&[p, q, r], &[one]) => vec![[(p, one), (q, one), (r, one)]],
            (&[a, b], &[c, d]) => {
                // The four vertices are a cycle: each pair of adjacent
                // vertices shares a corner.
                let quad = [(a, c), (a, d), (b, d), (b, c)];
                vec![[quad[0], quad[1], quad[2]], [quad[0], quad[2], quad[3]]]
            }
            _ => Vec::new(),
        };
        let away = inner.first().copied().zip(outer.first().copied());
        for triangle in triangles {
            let away = away.expect("a tetrahedron with a triangle has corners inside and outside");
            let [a, b, c] = oriented(triangle, &corners, away)
                .map(|(inside, outside)| self.vertex(corners[inside], corners[outside], outward));
            self.mesh.triangles.push([a, b, c]);
        }
    }

    /// Returns the vertex on the edge between the points `a` and `b` of the
    /// lattice. Adds the vertex if the mesh does not have it. `outward` is
    /// the normal to use if the field has no gradient at the vertex.
    fn vertex(&mut self, a: [usize; 3], b: [usize; 3], outward: Vec3) -> usize {
        // Order the ends by their position, so that both tetrahedra that
        // share the edge calculate the same vertex.
        let (first, second) = ((a, self.at(a)), (b, self.at(b)));
        let ((low, (low_position, low_value)), (high, (high_position, high_value))) =
            match first.1.0 < second.1.0 {
                true => (first, second),
                false => (second, first),
            };
        let key = (low_position, high_position);
        if let Some(&vertex) = self.on_edge.get(&key) {
            return vertex;
        }
        // One end is inside and the other is not, so the values differ.
        let t = (self.level - low_value) / (high_value - low_value);
        let lattice = self.volume.lattice();
        let (from, to) = (lattice.point(low), lattice.point(high));
        let position = from + (to - from) * t;
        let gradient = self.gradient(low) * (1.0 - t) + self.gradient(high) * t;
        let normal = (-gradient)
            .direction()
            .or_else(|| outward.direction())
            .expect("the field changes along the edge, so the tetrahedron has a gradient");
        let vertex = self.mesh.vertices.len();
        self.mesh.vertices.push(position);
        self.mesh.normals.push(normal);
        self.on_edge.insert(key, vertex);
        vertex
    }

    /// Returns the gradient of the field at the point with `index`, from
    /// the differences of the values of the adjacent points. At a face of
    /// the box, the difference uses the point on the face.
    fn gradient(&self, index: [usize; 3]) -> Vec3 {
        let lattice = self.volume.lattice();
        let counts = lattice.counts();
        let component = |axis: usize| {
            let (mut lower, mut upper) = (index, index);
            lower[axis] = index[axis].saturating_sub(1);
            upper[axis] = (index[axis] + 1).min(counts[axis] - 1);
            let steps = upper[axis] - lower[axis];
            match steps {
                0 => 0.0,
                _ => (self.at(upper).1 - self.at(lower).1) / (steps as f64 * lattice.spacing()),
            }
        };
        Vec3::from([0, 1, 2].map(component))
    }
}

/// Returns `triangle` with its vertices in counter-clockwise order when
/// you look at it from the outside.
///
/// Each vertex of `triangle` is an edge between two of `corners`. `away` is
/// a corner inside and a corner outside. The function decides the order
/// from the midpoints of the edges, not from the vertices. The midpoints
/// never make a triangle with zero area, and their plane separates the
/// corners inside from the corners outside, as the plane of the vertices
/// does. Therefore the order is correct when the vertices make a triangle
/// with an area, and adjacent triangles agree when they do not. A vertex at
/// a corner, where the value is equal to the level, makes a triangle with
/// zero area.
fn oriented(
    triangle: [(usize, usize); 3],
    corners: &[[usize; 3]; 4],
    away: (usize, usize),
) -> [(usize, usize); 3] {
    let corner = |k: usize| Vec3::from(corners[k].map(|i| i as f64));
    let [a, b, c] = triangle.map(|(p, q)| (corner(p) + corner(q)) * 0.5);
    let outward = corner(away.1) - corner(away.0);
    let [first, second, third] = triangle;
    match (b - a).cross(c - a).dot(outward) < 0.0 {
        true => [first, third, second],
        false => triangle,
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use super::*;
    use crate::Lattice;

    /// Returns the number of times that each directed edge occurs in the
    /// triangles of `mesh`.
    fn directed_edges(mesh: &Mesh) -> HashMap<(usize, usize), usize> {
        mesh.triangles()
            .iter()
            .flat_map(|&[a, b, c]| [(a, b), (b, c), (c, a)])
            .fold(HashMap::new(), |mut counts, edge| {
                *counts.entry(edge).or_insert(0) += 1;
                counts
            })
    }

    /// Returns `true` if each edge of `mesh` is in exactly two triangles,
    /// and the two triangles go along the edge in opposite directions.
    fn is_closed_and_consistent(mesh: &Mesh) -> bool {
        let edges = directed_edges(mesh);
        edges
            .iter()
            .all(|(&(a, b), &count)| count == 1 && edges.get(&(b, a)) == Some(&1))
    }

    /// Returns the Euler characteristic: vertices − edges + faces.
    fn euler_characteristic(mesh: &Mesh) -> i64 {
        let edges: HashSet<(usize, usize)> = directed_edges(mesh)
            .into_keys()
            .map(|(a, b)| (a.min(b), a.max(b)))
            .collect();
        mesh.vertices().len() as i64 - edges.len() as i64 + mesh.triangles().len() as i64
    }

    /// Returns the volume that `mesh` encloses. The volume is positive if
    /// the triangles face out.
    fn enclosed_volume(mesh: &Mesh) -> f64 {
        mesh.triangles()
            .iter()
            .map(|triangle| {
                let [a, b, c] = triangle.map(|v| mesh.vertices()[v] - Point3::ORIGIN);
                a.dot(b.cross(c)) / 6.0
            })
            .sum()
    }

    fn sphere(centre: Point3, radius: f64, spacing: f64) -> Mesh {
        let lattice = Lattice::around([centre], radius + 0.5, spacing).unwrap();
        let volume = Volume::of(lattice, |point| -point.distance(centre));
        isosurface(&volume, -radius).unwrap()
    }

    #[test]
    fn a_sphere_is_closed_with_the_topology_of_a_sphere() {
        let mesh = sphere(Point3::new(0.3, -0.2, 0.1), 1.3, 0.1);
        assert!(!mesh.is_empty());
        assert!(is_closed_and_consistent(&mesh));
        assert_eq!(euler_characteristic(&mesh), 2);
    }

    #[test]
    fn the_vertices_of_a_sphere_are_on_the_sphere() {
        let centre = Point3::new(0.3, -0.2, 0.1);
        let mesh = sphere(centre, 1.3, 0.1);
        let worst = mesh
            .vertices()
            .iter()
            .map(|vertex| (vertex.distance(centre) - 1.3).abs())
            .fold(0.0, f64::max);
        assert!(worst < 0.01, "{worst}");
    }

    #[test]
    fn the_triangles_and_the_normals_of_a_sphere_face_out() {
        let centre = Point3::new(0.3, -0.2, 0.1);
        let mesh = sphere(centre, 1.3, 0.1);
        let exact = 4.0 / 3.0 * std::f64::consts::PI * 1.3_f64.powi(3);
        let volume = enclosed_volume(&mesh);
        assert!((volume - exact).abs() < 0.01 * exact, "{volume} {exact}");
        let radial = |vertex: Point3| (vertex - centre).direction().unwrap();
        assert!(
            mesh.vertices()
                .iter()
                .zip(mesh.normals())
                .all(|(&vertex, normal)| normal.along(radial(vertex).vector()) > 0.995)
        );
    }

    #[test]
    fn a_surface_through_points_of_the_lattice_is_closed() {
        // The points 1 Å from the origin along each axis are points of the
        // lattice. Their value is equal to the level, so some triangles
        // have zero area.
        let lattice = Lattice::around([Point3::ORIGIN], 1.5, 0.25).unwrap();
        let volume = Volume::of(lattice, |point| -point.distance(Point3::ORIGIN));
        assert!(volume.values().contains(&-1.0));
        let mesh = isosurface(&volume, -1.0).unwrap();
        assert!(is_closed_and_consistent(&mesh));
        assert_eq!(euler_characteristic(&mesh), 2);
    }

    #[test]
    fn a_torus_has_the_topology_of_a_torus() {
        // A ring with a radius of 1.5 Å and a tube with a radius of 0.5 Å,
        // around the z axis.
        let lattice = Lattice::new(Point3::new(-2.2, -2.2, -0.8), 0.1, [45, 45, 17]).unwrap();
        let volume = Volume::of(lattice, |point| {
            let [x, y, z]: [f64; 3] = point.into();
            let ring = (x.hypot(y) - 1.5).hypot(z);
            -ring
        });
        let mesh = isosurface(&volume, -0.5).unwrap();
        assert!(is_closed_and_consistent(&mesh));
        assert_eq!(euler_characteristic(&mesh), 0);
    }

    #[test]
    fn a_surface_that_meets_the_box_is_open_and_its_normals_point_to_lower_values() {
        let lattice = Lattice::new(Point3::ORIGIN, 0.5, [4, 4, 4]).unwrap();
        let volume = Volume::of(lattice, |point| {
            let [x, _, _]: [f64; 3] = point.into();
            x
        });
        let mesh = isosurface(&volume, 0.7).unwrap();
        assert!(!is_closed_and_consistent(&mesh));
        assert!(
            mesh.normals()
                .iter()
                .all(|n| n.along(-Direction::X.vector()) > 0.999)
        );
        assert!(
            mesh.vertices()
                .iter()
                .all(|v| (<[f64; 3]>::from(*v)[0] - 0.7).abs() < 1e-12)
        );
    }

    #[test]
    fn a_field_with_no_value_above_the_level_has_no_surface() {
        let lattice = Lattice::new(Point3::ORIGIN, 1.0, [3, 3, 3]).unwrap();
        let volume = Volume::of(lattice, |_| 1.0);
        assert!(isosurface(&volume, 1.0).unwrap().is_empty());
    }

    #[test]
    fn isosurface_rejects_inputs_that_are_not_valid() {
        let lattice = Lattice::new(Point3::ORIGIN, 1.0, [2, 2, 2]).unwrap();
        let volume = Volume::of(lattice, |_| 0.0);
        assert!(matches!(
            isosurface(&volume, f64::NAN),
            Err(IsosurfaceError::Level { .. })
        ));
        assert_eq!(
            isosurface(&Volume::new(lattice), 0.5),
            Err(IsosurfaceError::Incomplete {
                values: 0,
                points: 8
            })
        );
        let volume = Volume::of(lattice, |point| match point == Point3::ORIGIN {
            true => f64::INFINITY,
            false => 0.0,
        });
        assert_eq!(
            isosurface(&volume, 0.5),
            Err(IsosurfaceError::NotFinite { position: 0 })
        );
    }

    #[test]
    fn an_obj_file_has_a_line_for_each_vertex_normal_and_triangle() {
        let mesh = sphere(Point3::ORIGIN, 0.6, 0.3);
        let mut file = Vec::new();
        mesh.write_obj(&mut file).unwrap();
        let text = String::from_utf8(file).unwrap();
        let count = |prefix: &str| text.lines().filter(|line| line.starts_with(prefix)).count();
        assert_eq!(count("v "), mesh.vertices().len());
        assert_eq!(count("vn "), mesh.normals().len());
        assert_eq!(count("f "), mesh.triangles().len());
        let largest = text
            .lines()
            .filter_map(|line| line.strip_prefix("f "))
            .flat_map(|faces| faces.split_whitespace())
            .map(|face| face.split("//").next().unwrap().parse::<usize>().unwrap())
            .max()
            .unwrap();
        assert_eq!(largest, mesh.vertices().len());
    }
}
