bin_PROGRAMS=transientx_fil replot_fil transientx_dm_export

AM_CPPFLAGS=-I$(top_srcdir)/include
LDADD=-lxmodule -lxutils -lxcontainer -lxformats -lymw16

transientx_fil_SOURCES=dedisperse_fil.cpp singlepulse.cpp boxcar.cpp cluster.cpp candplot.cpp streaming_blocks.cpp streaming_filterbank_reader.cpp
replot_fil_SOURCES=replot_fil.cpp candidate.cpp archivewriter_tx.cpp
transientx_dm_export_SOURCES=transientx_dm_export.cpp
