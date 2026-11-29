from mepi import lib_log
import numpy as np
from casatools import msmetadata
from casatools import table as tbtool
from contextlib import contextmanager

log = lib_log.log

# this is missing in casatools.table, so we wrap it in a context manager to ensure proper closing
@contextmanager
def open_table(path, readonly=False):
    tb = tbtool()
    tb.open(path, nomodify=readonly)
    try:
        yield tb
    finally:
        tb.close()

class MS:
    def __init__(self, msfile):
        self.msfile = msfile
        self.log = log
        log.info(f"Opening MS: {msfile}")
        with open_table(self.msfile + '::SPECTRAL_WINDOW') as t:
            self.freq_center = t.getcol('CHAN_FREQ').T[0].mean() # Hz - .T for casa tables, not needed for pyrap tables
        self.band = self.get_band()

    # Known band tokens in the SPECTRAL_WINDOW NAME (case-insensitive)
    _BAND_TOKENS = ('UHF', 'S2', 'S1', 'S0', 'S', 'L')  # order matters: longer/specific first

    def get_band(self):
        """
        Identify the MeerKAT receiver band from the SPECTRAL_WINDOW NAME metadata.

        MeerKAT MSes store the receiver name in the NAME column of the
        SPECTRAL_WINDOW subtable (e.g. 'MeerKAT:UHF', 'MeerKAT:L', 'MeerKAT:S').
        Falls back to central frequency if the name is absent or unrecognised.

        Returns
        -------
        str
            Band name: one of 'UHF', 'L', 'S0', 'S1', 'S2'.
            Returns 'UNKNOWN' if detection fails.
        """
        with open_table(self.msfile + '::SPECTRAL_WINDOW') as t:
            spw_name = t.getcol('NAME')[0].upper()

        for token in self._BAND_TOKENS:
            if token in spw_name:
                self.log.info(f"Band detection: SPW NAME '{spw_name}' -> {token}")
                return token

        # Fallback: use central frequency
        self.log.warning(f"Could not parse band from SPW NAME '{spw_name}', falling back to frequency.")
        if self.freq_center < 1.0e9:
            band = 'UHF'
        elif self.freq_center < 1.8e9:
            band = 'L'
        elif self.freq_center < 2.6e9:
            band = 'S0'
        elif self.freq_center < 3.1e9:
            band = 'S1'
        else:
            band = 'S2'
        self.log.info(f"Band detection: central freq {self.freq_center*1e-6:.0f} MHz -> {band}")
        return band

    def get_good_spw(self):
        """
        Return the SPW selection string for RFI-clean channels of the current band.

        Returns
        -------
        str
            CASA-style SPW selection (e.g. '0:842~869MHz').
        """
        good_chans = {
            'UHF': '0:842~869MHz',
            'L':   '0:1326~1367MHz',
            'S0':  '0:2010~2096MHz',
            'S1':  '0:2517~2603MHz',
            'S2':  '0:2876~2962MHz',
        }
        spw_good = good_chans.get(self.band)
        if spw_good is None:
            raise ValueError(f"No good channel selection defined for band '{self.band}'")
        self.log.info(f"Good channels for band {self.band}: {spw_good}")
        return spw_good

    def _find_fields_for_intent(self, intent_pattern):
        """
        Return a list of field names whose scan intent matches intent_pattern.
        Returns a single name string if only one match, otherwise a list.
        """
        msmd = msmetadata()
        msmd.open(self.msfile)
        try:
            fields = list(msmd.fieldsforintent(intent_pattern, asnames=True))
        finally:
            msmd.close()
        if not fields:
            self.log.warning(f"No field found for intent '{intent_pattern}'")
            return None
        self.log.info(f"Found fields for intent '{intent_pattern}': {fields}")
        return fields

    def find_bandpass_calibrator(self):
        """Return the field name used as bandpass calibrator (intent CALIBRATE_BANDPASS*)."""
        return self._find_fields_for_intent("CALIBRATE_BANDPASS*")

    def find_phase_calibrator(self):
        """Return the field name used as phase calibrator (intent CALIBRATE_PHASE*)."""
        return self._find_fields_for_intent("CALIBRATE_PHASE*")

    def find_targets(self):
        """Return a list of field names used as target (intent TARGET*)."""
        return self._find_fields_for_intent("TARGET*")

    def target_phasecal_map(self):
        """Return {target_name: phase_calibrator_name}.

        For every TARGET scan, take the phase-calibrator scans immediately before and after it in time.
        In G-T-T-G observing cycles both are the same field. If they differ, or one side is
        missing, the calibrator closest on the sky among the candidates is used and a warning is logged.
        A target observed in several scans must map to a single calibrator, otherwise an error is raised.
        """
        import numpy as np
        msmd = msmetadata()
        msmd.open(self.msfile)
        try:
            scans = sorted(msmd.scannumbers(), key=lambda s: np.min(msmd.timesforscan(s)))
            info = []
            for s in scans:
                fname = msmd.fieldsforscan(s, asnames=True)[0]
                intents = ','.join(msmd.intentsforscan(s))
                info.append((s, fname, intents))
            fid = {n: i for i, n in enumerate(msmd.fieldnames())}
            def radec(name):
                pc = msmd.phasecenter(fid[name])
                return pc['m0']['value'], pc['m1']['value']
            def sep(a, b):
                (ra1, de1), (ra2, de2) = radec(a), radec(b)
                return np.degrees(np.arccos(np.clip(np.sin(de1)*np.sin(de2) + np.cos(de1)*np.cos(de2)*np.cos(ra1-ra2), -1, 1)))
            is_pc = lambda it: 'CALIBRATE_PHASE' in it
            result = {}
            for k, (s, fname, intents) in enumerate(info):
                if 'TARGET' not in intents:
                    continue
                prev = next((info[j][1] for j in range(k-1, -1, -1) if is_pc(info[j][2])), None)
                nxt = next((info[j][1] for j in range(k+1, len(info)) if is_pc(info[j][2])), None)
                cands = [c for c in (prev, nxt) if c is not None]
                if not cands:
                    raise ValueError(f'No phase calibrator scan around target scan {s} ({fname})')
                if len(set(cands)) > 1 or len(cands) == 1:
                    choice = min(set(cands), key=lambda c: sep(fname, c))
                    self.log.warning(f'Target scan {s} ({fname}): bracketing phase cals {prev} / {nxt}; using closest on sky: {choice}')
                else:
                    choice = cands[0]
                if fname in result and result[fname] != choice:
                    raise ValueError(f'Target {fname} maps to two phase calibrators: {result[fname]} and {choice}')
                result[fname] = choice
            for t, pc in result.items():
                self.log.info(f'Target {t} -> phase calibrator {pc} (separation {sep(t, pc):.1f} deg)')
            return result
        finally:
            msmd.close()

    # Known 3C286 / J1331+3030 aliases used as pol calibrator at MeerKAT
    # 3C138 (J0521+1638) added; 3C286 is preferred if both are present
    _POL_CAL_NAMES = ('J1331+3030', '3C286', '3c286', 'J0521+1638', '3C138', '3c138')

    def find_pol_calibrator(self):
        """Return the field name used as polarisation calibrator.

        First checks if any field named J1331+3030 (or its aliases) is present
        in the MS, since MeerKAT observations sometimes lack a CALIBRATE_POL
        intent even when 3C286 is observed. Falls back to intent-based lookup.
        """
        msmd = msmetadata()
        msmd.open(self.msfile)
        try:
            all_fields = list(msmd.fieldnames())
        finally:
            msmd.close()

        for name in self._POL_CAL_NAMES:
            if name in all_fields:
                self.log.info(f"Polarisation calibrator found by name: {name}")
                return [name]

        return self._find_fields_for_intent("CALIBRATE_POL*")

    def get_spw_noedges(self):
        with open_table(self.msfile+"::SPECTRAL_WINDOW") as t:
            chan_freqs = t.getcol("CHAN_FREQ")
            nchan = chan_freqs.size
            spw_selection = f"0:{nchan//20}~{nchan - nchan//20 - 1}" # select all channels but the first and last 5%
            self.log.debug(f"SPW selection (no edges): {spw_selection} - total {nchan} channels, excluding first and last {nchan//20} channels")
            return spw_selection

    def find_reference_antenna(self, field='', ncand=5):
        """
        Return a central, stable reference antenna.

        Candidates are the `ncand` unflagged antennas closest to the centroid of the array (ITRF positions
        from the ANTENNA subtable). Among them, the one with the lowest fraction of flagged visibilities
        (flagdata summary, optionally restricted to `field`, e.g. the bandpass calibrator) is returned.
        Central antennas have short baselines to most of the array and are the most stable phase reference.
        """
        import casatasks
        with open_table(self.msfile + '::ANTENNA') as t:
            names = list(t.getcol('NAME'))
            positions = np.asarray(t.getcol('POSITION'))   # casatools: shape (3, nant)
            flags = t.getcol('FLAG_ROW')
        if positions.shape[0] == 3 and positions.shape[1] == len(names):
            positions = positions.T                         # -> (nant, 3), ITRF XYZ in metres
        ok = [i for i in range(len(names)) if not flags[i]]
        if not ok:
            self.log.warning("No unflagged antenna found to use as reference.")
            return None
        pos = positions[ok]
        dist = np.linalg.norm(pos - pos.mean(axis=0), axis=1)
        cands = [names[ok[j]] for j in np.argsort(dist)[:ncand]]
        dmap = {names[ok[j]]: dist[j] for j in range(len(ok))}
        summ = casatasks.flagdata(vis=self.msfile, mode='summary', field=field, flagbackup=False)
        frac = {}
        for a in cands:
            st = summ.get('antenna', {}).get(a)
            frac[a] = st['flagged'] / st['total'] if st and st['total'] > 0 else 1.0
        best = min(cands, key=lambda a: (frac[a], dmap[a]))
        self.log.info("Reference antenna candidates (closest to array centre): " +
                      ", ".join(f"{a} ({dmap[a]:.0f} m, {100*frac[a]:.1f}% flagged)" for a in cands))
        self.log.info(f"Selected reference antenna: {best}")
        return best

    def swap_feeds(self, column='DATA'):
        """
        swaps feeds of column (column) for the whole MS to correct for the wrong interpretation of the polarisation.
        This is needed for MeerKAT to have the correct polarisation information in the final products.

        Args:
            fields (list): list of field IDs to correct

        Returns:

        """        

        # Change RECEPTOR_ANGLE : DEFAULT IS -90DEG but should be fixed with the initial swap and set to 0 for the correct interpretation of the polarisation.
        with open_table(self.msfile+'::FEED') as tb:
            feed_angle = tb.getcol('RECEPTOR_ANGLE')
            if np.all(feed_angle == 0):
                self.log.info("Feeds already flipped, skipping.")
                return

        self.log.info("Flipping feeds for datacolumn: '{}'".format(column))

        with open_table(self.msfile+"::DATA_DESCRIPTION") as t:
            spwsel = t.getcol("SPECTRAL_WINDOW_ID")[0]
            poldescsel = t.getcol("POLARIZATION_ID")[0]

        with open_table(self.msfile+"::POLARIZATION") as t:
                poltype = t.getcol("CORR_TYPE").T[poldescsel] # trasnpose is only necessary if using CASA tables, not if using pyrap tables
                # must be linear
                if any(poltype - np.array([9,10,11,12]) != 0):
                    raise RuntimeError("Must be full correlation linear system being corrected")

        with open_table(self.msfile+"::SPECTRAL_WINDOW") as t:
                chan_freqs = t.getcol("CHAN_FREQ").T[spwsel]
                nchan = chan_freqs.size
            
            #timepaunix = np.array(list(map(lambda x: x.replace(tzinfo=pytz.UTC).timestamp(), timepadt)))
        nrowsput = 0
        with open_table(self.msfile, readonly=False) as t:
            nrow = t.nrows()
            nchunk = nrow // 1000 + int(nrow % 1000 > 0)
            for ci in range(nchunk):
                cl = ci * 1000
                crow = min(nrow - ci * 1000, 1000)
                data = t.getcol(column, startrow=cl, nrow=crow)  # shape: (4, nchan, crow)
                if data.shape[0] != 4:
                    raise RuntimeError("Data must be full correlation")
                data = data.T.reshape(crow, nchan, 2, 2)  # -> (crow, nchan, 2, 2)

                def give_crossphase_mat(phase, nrow, nchan, conjugate=False):
                    ones = np.ones(nchan*nrow)
                    zeros = np.zeros(nchan*nrow)
                    e = np.exp((1.j if not conjugate else -1.j) * np.deg2rad(phase)) * ones
                    return np.array([e,zeros,zeros,ones]).T.reshape(nrow, nchan, 2, 2)

                # need to apply anti-diagonal
                FVmat = np.array([np.zeros(nchan*crow),
                                            np.ones(nchan*crow),
                                            np.ones(nchan*crow),
                                            np.zeros(nchan*crow)]).T.reshape(crow, nchan, 2, 2)
                        
                # cojugate exp for left antenna
                XA1 = give_crossphase_mat(0.0, nrow=crow, nchan=nchan,conjugate=True)
                XA2 = give_crossphase_mat(0.0, nrow=crow, nchan=nchan,conjugate=False)

                JA1 = np.matmul(FVmat, XA1)
                JA2 = np.matmul(XA2, FVmat)

                corr_data = np.matmul(JA1, np.matmul(data, JA2)).reshape(crow, nchan, 4).T  # -> (4, nchan, crow)
                t.putcol(column, corr_data, startrow=cl, nrow=crow)
                self.log.debug("\tCorrected chunk {}/{}".format(ci+1, nchunk))
                nrowsput += crow
            assert nrow == nrowsput

        with open_table(self.msfile+'/FEED', readonly=False) as tb:
            feed_angle = tb.getcol('RECEPTOR_ANGLE')
            new_feed_angle = np.zeros(feed_angle.shape)
            tb.putcol('RECEPTOR_ANGLE', new_feed_angle)
