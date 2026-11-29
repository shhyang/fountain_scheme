use fountain_engine::traits::{CodeScheme, DataOperator};
use fountain_engine::types::DecodeStatus;
use fountain_scheme::rfc::r10::{Raptor10Decoder, Raptor10Encoder, Raptor10SysCode};
use fountain_operators::VecDataOperater;

#[test]
fn r10_recovers_with_one_systematic_missing() {
    let k = 13usize;
    let t = 32usize;
    let scheme = Raptor10SysCode::new_with_default_setting(k);
    let params = scheme.get_params();
    let mut src = vec![0u8; k * t];
    for (i, b) in src.iter_mut().enumerate() {
        *b = (i % 251) as u8;
    }

    let mut enc_op = VecDataOperater::new(t);
    for i in 0..k {
        enc_op.insert_vector(&src[i * t..(i + 1) * t], i);
    }
    let mut encoder = Raptor10Encoder::new_with_operator(scheme.clone(), Box::new(enc_op), t);

    let mut decoder = Raptor10Decoder::new_with_operator(
        scheme.clone(),
        Box::new(VecDataOperater::new(t)),
        t,
    );

    let dropped = 1usize;
    let budget = k * 2;
    let mut recovered = false;
    for logical in 0..budget {
        if logical == dropped {
            continue;
        }
        let physical = if logical < params.k {
            logical
        } else {
            params.num_total() + (logical - params.k)
        };
        let mut symbol = vec![0u8; t];
        assert!(encoder.encode_into(physical, &mut symbol));
        let st = decoder.add_coded_vector(physical, &symbol);
        if st == DecodeStatus::Decoded {
            recovered = true;
            break;
        }
    }
    assert!(recovered, "stated sufficient budget was not sufficient");
    for i in 0..k {
        assert_eq!(decoder.get_data_vector(i), &src[i * t..(i + 1) * t]);
    }
}
