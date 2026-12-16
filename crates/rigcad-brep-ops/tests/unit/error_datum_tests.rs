    use super::{status, Error};
    use crate::datum::DatumRefusal;
    use rigcad_brep::error::datum::DatumFailure;
    use rigcad_brep::error::{Failure, Reason};

    #[test]
    fn a_datum_refusal_arrives_typed() {
        let e = Failure::new(
            "geom::datum::test",
            Reason::Datum(DatumFailure::ParallelPlanes),
        )
        .into_error();
        assert_eq!(status(e), Error::Datum(DatumRefusal::ParallelPlanes));
    }
