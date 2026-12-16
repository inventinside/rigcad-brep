//! Vector helpers over record and kernel `Vec3`, backed by C2's shared `geo-core` math.

use rigcad_brep_record::Vec3;

/// Below this length a vector has no direction ([`VecExt::normalized`]).
const EPS: f64 = 1e-9;

/// Products, lengths, distances and directions of a [`Vec3`].
#[allow(clippy::len_without_is_empty)]
pub(crate) trait VecExt: Sized {
    #[cfg_attr(not(test), allow(dead_code))]
    fn dot(self, o: Self) -> f64;
    #[cfg_attr(not(test), allow(dead_code))]
    fn cross(self, o: Self) -> Self;
    #[cfg_attr(not(test), allow(dead_code))]
    fn len2(self) -> f64;
    fn len(self) -> f64;
    fn dist(self, o: Self) -> f64;
    /// The unit vector, `None` when shorter than 1e-9 or not finite.
    fn normalized(self) -> Option<Self>;
    /// Distance from this point to the segment `a`–`b`.
    fn dist_to_segment(self, a: Self, b: Self) -> f64;
    /// Whether every coordinate is finite.
    #[allow(clippy::wrong_self_convention)]
    fn is_finite(self) -> bool;
}

macro_rules! vec_ext {
    ($v:ty) => {
        impl VecExt for $v {
            #[inline]
            fn dot(self, o: $v) -> f64 {
                geo_core::dot([self.x, self.y, self.z], [o.x, o.y, o.z])
            }
            #[inline]
            fn cross(self, o: $v) -> $v {
                let c = geo_core::cross([self.x, self.y, self.z], [o.x, o.y, o.z]);
                <$v>::new(c[0], c[1], c[2])
            }
            #[inline]
            fn len2(self) -> f64 {
                let a = [self.x, self.y, self.z];
                geo_core::dot(a, a)
            }
            #[inline]
            fn len(self) -> f64 {
                geo_core::length([self.x, self.y, self.z])
            }
            #[inline]
            fn dist(self, o: $v) -> f64 {
                geo_core::dist([self.x, self.y, self.z], [o.x, o.y, o.z])
            }
            #[inline]
            fn normalized(self) -> Option<$v> {
                geo_core::try_normalize([self.x, self.y, self.z], EPS)
                    .map(|u| <$v>::new(u[0], u[1], u[2]))
            }
            #[inline]
            fn is_finite(self) -> bool {
                self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
            }
            #[inline]
            fn dist_to_segment(self, a: $v, b: $v) -> f64 {
                geo_core::point_segment_distance_3d(
                    [self.x, self.y, self.z],
                    [a.x, a.y, a.z],
                    [b.x, b.y, b.z],
                )
                .0
            }
        }
    };
}

vec_ext!(Vec3);
vec_ext!(rigcad_brep::Vec3);
