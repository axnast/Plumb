//! Nominal geometry stored in a B-rep: surfaces and curves.

use plumb_geom::{Circle, Cone, Curve, Cylinder, Ellipse, Line, Plane, Sphere, Surface, Torus};
use plumb_math::{Aabb, Vec2, Vec3};

/// The analytic surface of a face.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SurfaceGeom {
    Plane(Plane),
    Cylinder(Cylinder),
    Cone(Cone),
    Sphere(Sphere),
    Torus(Torus),
}

impl From<Plane> for SurfaceGeom {
    fn from(value: Plane) -> Self {
        Self::Plane(value)
    }
}

impl From<Cylinder> for SurfaceGeom {
    fn from(value: Cylinder) -> Self {
        Self::Cylinder(value)
    }
}

impl From<Cone> for SurfaceGeom {
    fn from(value: Cone) -> Self {
        Self::Cone(value)
    }
}

impl From<Sphere> for SurfaceGeom {
    fn from(value: Sphere) -> Self {
        Self::Sphere(value)
    }
}

impl From<Torus> for SurfaceGeom {
    fn from(value: Torus) -> Self {
        Self::Torus(value)
    }
}

impl Surface for SurfaceGeom {
    fn eval(&self, uv: Vec2) -> Vec3 {
        match self {
            Self::Plane(s) => s.eval(uv),
            Self::Cylinder(s) => s.eval(uv),
            Self::Cone(s) => s.eval(uv),
            Self::Sphere(s) => s.eval(uv),
            Self::Torus(s) => s.eval(uv),
        }
    }

    fn d1(&self, uv: Vec2) -> (Vec3, Vec3) {
        match self {
            Self::Plane(s) => s.d1(uv),
            Self::Cylinder(s) => s.d1(uv),
            Self::Cone(s) => s.d1(uv),
            Self::Sphere(s) => s.d1(uv),
            Self::Torus(s) => s.d1(uv),
        }
    }

    fn bounds(&self) -> Option<Aabb> {
        match self {
            Self::Plane(s) => s.bounds(),
            Self::Cylinder(s) => s.bounds(),
            Self::Cone(s) => s.bounds(),
            Self::Sphere(s) => s.bounds(),
            Self::Torus(s) => s.bounds(),
        }
    }

    fn closest_point(&self, p: Vec3) -> (Vec2, f64) {
        match self {
            Self::Plane(s) => s.closest_point(p),
            Self::Cylinder(s) => s.closest_point(p),
            Self::Cone(s) => s.closest_point(p),
            Self::Sphere(s) => s.closest_point(p),
            Self::Torus(s) => s.closest_point(p),
        }
    }

    fn invert(&self, p: Vec3) -> Option<Vec2> {
        match self {
            Self::Plane(s) => s.invert(p),
            Self::Cylinder(s) => s.invert(p),
            Self::Cone(s) => s.invert(p),
            Self::Sphere(s) => s.invert(p),
            Self::Torus(s) => s.invert(p),
        }
    }

    fn param_metric(&self, uv: Vec2) -> f64 {
        match self {
            Self::Plane(s) => s.param_metric(uv),
            Self::Cylinder(s) => s.param_metric(uv),
            Self::Cone(s) => s.param_metric(uv),
            Self::Sphere(s) => s.param_metric(uv),
            Self::Torus(s) => s.param_metric(uv),
        }
    }

    fn periods(&self) -> (Option<f64>, Option<f64>) {
        match self {
            Self::Plane(s) => s.periods(),
            Self::Cylinder(s) => s.periods(),
            Self::Cone(s) => s.periods(),
            Self::Sphere(s) => s.periods(),
            Self::Torus(s) => s.periods(),
        }
    }
}

impl SurfaceGeom {
    /// The plane, when this is one.
    #[must_use]
    pub fn as_plane(&self) -> Option<&Plane> {
        match self {
            Self::Plane(plane) => Some(plane),
            _ => None,
        }
    }
}

/// The analytic curve of an edge or pcurve.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CurveGeom {
    Line(Line),
    Circle(Circle),
    Ellipse(Ellipse),
}

impl From<Line> for CurveGeom {
    fn from(value: Line) -> Self {
        Self::Line(value)
    }
}

impl From<Circle> for CurveGeom {
    fn from(value: Circle) -> Self {
        Self::Circle(value)
    }
}

impl From<Ellipse> for CurveGeom {
    fn from(value: Ellipse) -> Self {
        Self::Ellipse(value)
    }
}

impl Curve for CurveGeom {
    fn eval(&self, t: f64) -> Vec3 {
        match self {
            Self::Line(c) => c.eval(t),
            Self::Circle(c) => c.eval(t),
            Self::Ellipse(c) => c.eval(t),
        }
    }

    fn derivative(&self, t: f64) -> Vec3 {
        match self {
            Self::Line(c) => c.derivative(t),
            Self::Circle(c) => c.derivative(t),
            Self::Ellipse(c) => c.derivative(t),
        }
    }

    fn bounds(&self) -> Option<Aabb> {
        match self {
            Self::Line(c) => c.bounds(),
            Self::Circle(c) => c.bounds(),
            Self::Ellipse(c) => c.bounds(),
        }
    }

    fn closest_point(&self, p: Vec3) -> (f64, f64) {
        match self {
            Self::Line(c) => c.closest_point(p),
            Self::Circle(c) => c.closest_point(p),
            Self::Ellipse(c) => c.closest_point(p),
        }
    }
}
