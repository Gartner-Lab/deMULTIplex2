"""Reference values from R 4.4.2, RNGkind("Mersenne-Twister", "Inversion", "Rejection")."""

import numpy as np
import pytest

from demultiplex2._rng import RRNG


@pytest.mark.parametrize(
    "seed, words",
    [
        (0, [3851285149, 1140351025, 1598259979, 2460386461, 3900722756]),
        (1, [1140351025, 1598259979, 2460386461, 3900722756, 866217298]),
        (-1, [2090219621, 821907513, 4266070240, 630083231, 1037618920]),
        (42, [3929062039, 4024708254, 1228959944, 3566745395, 2756276016]),
        (2147483647, [2962099043, 4242891583, 845095910, 3918953881, 4055956974]),
        (-2147483647, [2413843255, 2472259597, 1589557147, 613973314, 4290338388]),
    ],
)
def test_uniform_matches_r(seed, words):
    # set.seed(seed); runif(5) * 2^32
    rng = RRNG(np.int64(seed))
    np.testing.assert_array_equal(rng.uniform(5) * 2**32, words)


@pytest.mark.parametrize(
    "n, indices, next_word",
    [
        (1, [0], 3385744776),
        (4, [2, 3, 0, 1], 4039276229),
        (17, [14, 2, 13, 15, 9, 1, 5, 4, 3, 10], 2910143720),
        (32769, [2985, 1841, 25717, 3370, 29924, 29939, 29709, 11637, 4760, 6745], 3864718820),
        (65536, [51662, 57869, 2985, 58485, 29924, 29709, 37528, 58970, 2756, 62554], 3820542271),
        (100000, [51662, 57869, 2985, 29924, 95245, 68292, 62554, 45403, 65160, 46434], 2336745783),
    ],
)
def test_sample_matches_r_across_rejections_and_word_boundaries(n, indices, next_word):
    # set.seed(123); sample.int(n, min(n, 10)) - 1; runif(1) * 2^32
    rng = RRNG(123)
    np.testing.assert_array_equal(rng.sample_indices(n, len(indices)), indices)
    assert rng.uniform(1)[0] * 2**32 == next_word


@pytest.mark.parametrize(
    "n, total, next_word",
    [
        (11000, 54988023, 3150839222),
        (65537, 330306365, 1793770389),
        (10000000, 49823888308, 3524705433),
        (10000001, 49835479408, 2637672803),
    ],
)
def test_class_cap_and_hash_sampling(n, total, next_word):
    # set.seed(1); sum(sample.int(n, 10000) - 1); runif(1) * 2^32
    rng = RRNG(1)
    indices = rng.sample_indices(n, 10000)
    assert indices.sum() == total
    assert np.unique(indices).size == 10000
    assert rng.uniform(1)[0] * 2**32 == next_word


def test_state_replays_an_interleaved_r_stream_across_mt_blocks():
    # set.seed(-42); invisible(runif(623)); sample.int(1001, 10) - 1
    # runif(4) * 2^32; head(.Random.seed, 7)
    original = RRNG(-42)
    original.uniform(623)
    saved = original.get_state()
    assert saved.dtype == np.int32
    assert saved.shape == (626,)
    replay = RRNG(0)
    replay.set_state(saved.tolist())
    for rng in (original, replay):
        sample = rng.sample_indices(1001, 10)
        np.testing.assert_array_equal(sample, [538, 505, 518, 920, 754, 452, 671, 383, 872, 149])
        words = rng.uniform(4) * 2**32
        np.testing.assert_array_equal(words, [1962194190, 4113821243, 1106289326, 3368929091])
        np.testing.assert_array_equal(
            rng.get_state()[:7],
            [10403, 13, -1968540758, 1949191149, -140370861, 1247608980, 149770123],
        )
    np.testing.assert_array_equal(original.get_state(), replay.get_state())
    assert saved[1] == 623


def test_zero_word_is_nudged_without_drawing_again():
    # set.seed(1); .Random.seed[2] <- 1L; .Random.seed[4] <- 0L
    # sprintf("%a", runif(1))
    rng = RRNG(1)
    state = rng.get_state()
    state[1] = 1
    state[3] = 0
    rng.set_state(state)
    assert rng.uniform(1)[0].hex() == "0x1.00000000fffffp-33"
    assert rng.get_state()[1] == 2


def test_empty_draws_and_invalid_requests_do_not_advance_state():
    rng = RRNG(1)
    state = rng.get_state()
    assert rng.sample_indices(0, 0).shape == (0,)
    assert rng.uniform(0).shape == (0,)
    with pytest.raises(ValueError):
        rng.sample_indices(5, 6)
    with pytest.raises(ValueError):
        rng.uniform(-1)
    for seed in (2**31, -(2**31)):
        with pytest.raises(ValueError):
            RRNG(seed)
    with pytest.raises(TypeError):
        RRNG(1.5)
    with pytest.raises(ValueError):
        rng.set_state(state[:-1])
    with pytest.raises(ValueError):
        rng.set_state(np.zeros(626, dtype=np.int32))
    np.testing.assert_array_equal(state, rng.get_state())
