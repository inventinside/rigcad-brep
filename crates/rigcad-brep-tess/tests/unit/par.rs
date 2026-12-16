    use super::*;

    #[test]
    fn keeps_order_and_errors() {
        let items: Vec<u32> = (0..1000).collect();
        let out = map("test", &items, true, |x| {
            if *x == 500 {
                Err(TessError::Invalid("five hundred".into()))
            } else {
                Ok(x * 2)
            }
        });
        assert_eq!(out.len(), 1000);
        for (i, r) in out.iter().enumerate() {
            match r {
                Ok(v) => assert_eq!(*v, 2 * u32::try_from(i).unwrap()),
                Err(_) => assert_eq!(i, 500),
            }
        }
    }

    #[test]
    fn a_panicking_item_is_that_items_error() {
        let out = map("test", &[1u32, 2, 3], true, |x| {
            assert!(*x != 2, "two");
            Ok(*x)
        });
        assert!(matches!(&out[1], Err(TessError::Internal(m)) if m.contains("two")));
        assert_eq!(out[0].as_ref().ok(), Some(&1));
        assert!(!guarded());
    }
