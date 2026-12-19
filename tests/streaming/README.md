# Streaming TransientX tests

The fixture filterbanks are kept outside this repository because each is 20 MB.
Point the tests at the previous synthetic dataset and at the binary under test:

```bash
cd /home/psr/src/TransientX-fork

TRANSIENTX_FIXTURE_DIR=/home/psr/src/transientx-fetch-pipeline/data \
TRANSIENTX_FIL=/home/psr/software/bin/transientx_fil \
YMW16_DIR=/home/psr/src/XLibs/src/ymw16 \
python3 -m pytest -q tests/streaming
```

`TRANSIENTX_FIL` may point to `src/singlepulse/transientx_fil` after a local
build. The tests do not modify the fixtures; all binary output goes to pytest's
temporary directories. The initial baseline covers the fixture contract and the
existing finite search path. Streaming equivalence tests are added with the
streaming input seam.
