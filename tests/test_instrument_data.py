"""instrument data conversion unit tests."""

import time
from datetime import datetime
from pathlib import Path
from typing import ClassVar

import numpy as np
import pandas as pd
import pytest

import seabirdscientific.instrument_data as si

test_data = Path("./tests/resources/test-data")


class TestReadCnvFile:
    def test_read_cnv_file_seasoft(self):
        file_path = test_data / "SBE37SM.cnv"
        dataset = si.read_cnv_file(file_path, "seasoft")

        expected_variables = {
            "t90C",
            "cSm",
            "prdM",
            "prdE",
            "depSM",
            "depSF",
            "sal",
            "flag",
        }
        assert expected_variables == set(dataset.data_vars)
        assert dataset.attrs["sample_interval"] == 120
        assert dataset["t90C"].name == "t90C"
        assert dataset["t90C"].attrs["long_name"] == "Temperature"
        assert dataset["t90C"].attrs["units"] == "ITS-90, deg C"
        assert dataset["t90C"][0] == 20.8989
        assert dataset["t90C"][-1] == -45.7713

    def test_duplicate_labels_seasoft(self):
        """
        Verify that duplicate labels are handled correctly.
        This .cnv file is from the Australian Institute of Marine Science
        """
        file_path = test_data / "WQR086CFACLWDB.cnv"
        dataset = si.read_cnv_file(file_path, "seasoft")

        expected_variables = {
            "prDM",
            "t90C",
            "cSm",
            "scan_count",
            "depSM",
            "timeS",
            "cpar",
            "spar",
            "turbWETntu",
            "flECOAFL",
            "par",
            "t90C_1",
            "cSm_1",
            "depSM_1",  # this duplicate "depSM" was a problem, increments to "depSM_1"
            "sal",
            "nbin",
            "flag",
        }

        assert expected_variables == set(dataset.data_vars)

        # MeasurementSeries should have the original label
        assert dataset["depSM_1"].attrs["sbs_name"] == "depSM"

        first_values = [dataset[key].sel(scan=0).item() for key in list(dataset.data_vars)]
        first_data_line = "1.006 28.0831 5.811991 5248 0.998 218.616 6.9285e+01 3.9379e+02 11.8057 0.8223 2.7316e+02 28.0829 5.811250 1.000 36.2666 31 0.0000e+00"
        expected_first_values = [float(v) for v in first_data_line.split()]
        assert first_values == expected_first_values

    # A minimal SeaSoft .cnv. Data lines are added by the tests below.
    seasoft_cnv_header = (
        "* Sea-Bird SBE 9 Data File:\n"
        "# nquan = 4\n"
        "# nvalues = 2\n"
        "# name 0 = prDM: Pressure, Digiquartz [db]\n"
        "# name 1 = mod: Modulo Word\n"
        "# name 2 = timeS: Time, Elapsed [seconds]\n"
        "# name 3 = flag:  0.000e+00\n"
        "# interval = seconds: 0.0416667\n"
        "*END*\n"
    )

    def test_read_cnv_seasoft_fixed_width(self, tmp_path):
        """SeaSoft writes 11-character columns. The modulo word has spaces
        inside its column, and a value can fill its column, so neither can
        be split on whitespace."""
        cnv = tmp_path / "fixed_width.cnv"
        cnv.write_text(
            self.seasoft_cnv_header
            # mod written as pressure temperature, status and modulo count
            + "      1.728 142  2  95      0.000  0.000e+00\n"
            # the middle mod value fills its 3 characters; timeS fills 11
            + "      1.752 141242  9812345.67890  0.000e+00\n"
        )
        dataset = si.read_cnv_file(cnv, "seasoft")

        assert dataset["prDM"].values.tolist() == [1.728, 1.752]
        assert dataset["mod"].values.tolist() == [95, 98]
        assert dataset["timeS"].values.tolist() == [0.0, 12345.6789]
        assert dataset["flag"].values.tolist() == [0.0, 0.0]

    def test_read_cnv_seasoft_whitespace_separated(self, tmp_path):
        """Lines that aren't in SeaSoft's fixed-width layout are split on
        whitespace, as before."""
        cnv = tmp_path / "whitespace.cnv"
        cnv.write_text(self.seasoft_cnv_header + "1.728 95 0.000 0.0\n1.752 98 0.042-1.0\n")
        dataset = si.read_cnv_file(cnv, "seasoft")

        assert dataset["prDM"].values.tolist() == [1.728, 1.752]
        assert dataset["mod"].values.tolist() == [95, 98]
        assert dataset["timeS"].values.tolist() == [0.0, 0.042]
        assert dataset["flag"].values.tolist() == [0.0, -1.0]

    def test_read_cnv_fathom(self):
        filepath = test_data / "SBE19plus_01906398_2019_07_15_0033.cnv"
        dataset = si.read_cnv_file(filepath)
        expected_variables = {
            "cSm",
            "prdM",
            "sbeoxMLL",
            "flag",
            "gswct",
            "gswsa",
            "sgth",
            "t90C",
            "sbeoxV",
            "pH",
            "timeS",
        }

        assert dataset.attrs.get("sample_interval") == 0.25
        assert set(dataset.data_vars) == expected_variables
        assert dataset["cSm"].attrs.get("sbs_name") == "cSm"
        assert dataset["cSm"].attrs.get("long_name") == "Conductivity"
        assert dataset["cSm"].attrs.get("units") == "S/m"
        assert dataset["cSm"][0] == 0.0896673177452
        assert dataset["cSm"][-1] == 1.1574933709080


class TestReadHex37smpOdo:
    def test_read_37SMPODO_hex(self):
        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
                si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE,
                si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE,
                si.SensorID.STRAIN_GAUGE_PRESSURE,
                si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
                si.SensorID.INSTRUMENT_DATE_TIME,
            ],
            si.SubModel.SBE37SMPODO,
        )

        columns = si.batch_convert_hex_to_dec(
            ["03AB8A0A5B492968C81899270877D308B5327396D4"],  # dataupload response
            sensor_layout,
        )

        hex_data = si._apply_transforms(columns, si.SubModel.SBE37SMPODO, sensor_layout)

        # Test case from instrument sample
        # Instrument tss response with output format 0 (raw decimal): 240522,  2651.285, 554963, 2229, 17.138, 0.612071,  27 Oct 2026, 17:07:32
        assert hex_data[str(si.SensorID.TEMPERATURE.value) + "_0"][0] == 240522
        assert round(hex_data[str(si.SensorID.CONDUCTIVITY.value) + "_0"][0], 3) == 2651.285
        assert (
            round(
                hex_data[str(si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE.value) + "_0"][0],
                5,
            )
            == 17.138
        )
        assert (
            round(hex_data[str(si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE.value) + "_0"][0], 6)
            == 0.612071
        )
        assert hex_data[str(si.SensorID.STRAIN_GAUGE_PRESSURE.value) + "_0"][0] == 554963
        assert hex_data[str(si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE.value) + "_0"][0] == 2229


class TestReadHex19plus:
    def test_read_19plus_hex(self):
        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
                si.SensorID.STRAIN_GAUGE_PRESSURE,
                si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
                si.SensorID.VOLTAGE_0,
                si.SensorID.VOLTAGE_1,
                si.SensorID.VOLTAGE_2,
                si.SensorID.VOLTAGE_3,
                si.SensorID.VOLTAGE_4,
                si.SensorID.VOLTAGE_5,
                si.SensorID.ECO_SERIAL_BACKSCATTERING_412,
                si.SensorID.ECO_SERIAL_BACKSCATTERING_440,
                si.SensorID.ECO_SERIAL_BACKSCATTERING_470,
                # si.SensorID.INSTRUMENT_DATE_TIME,
            ],
            si.SubModel.SBE19Plus,
        )

        columns = si.batch_convert_hex_to_dec(
            ["03EC410A918B0826F968C808C24891000100000003000000BF00321022"],  # fathom upload
            sensor_layout,
        )

        hex_data = si._apply_transforms(columns, si.SubModel.SBE19Plus, sensor_layout)

        # outputformat=2 (raw decimal) getsamples:0,0 response:  257089, 2705.543, 534265, 2.0465, 0.1711, 1.4173, 0.0001, 0.0000, 0.0002, 0.0000, 191, 50, 4130, 27 Oct 2026 17:32:03
        assert hex_data[str(si.SensorID.TEMPERATURE.value) + "_0"][0] == 257089
        assert round(hex_data[str(si.SensorID.CONDUCTIVITY.value) + "_0"][0], 3) == 2705.543
        assert hex_data[str(si.SensorID.STRAIN_GAUGE_PRESSURE.value) + "_0"][0] == 534265
        assert (
            round(hex_data[str(si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE.value) + "_0"][0], 4)
            == 2.0465
        )
        assert round(hex_data[str(si.SensorID.VOLTAGE_0.value)][0], 4) == 0.1711
        assert round(hex_data[str(si.SensorID.VOLTAGE_1.value)][0], 4) == 1.4173
        assert round(hex_data[str(si.SensorID.VOLTAGE_2.value)][0], 4) == 0.0001
        assert round(hex_data[str(si.SensorID.VOLTAGE_3.value)][0], 4) == 0.0000
        assert round(hex_data[str(si.SensorID.VOLTAGE_4.value)][0], 4) == 0.0002
        assert round(hex_data[str(si.SensorID.VOLTAGE_5.value)][0], 4) == 0.0000
        assert hex_data[str(si.SensorID.ECO_SERIAL_BACKSCATTERING_412.value) + "_0"][0] == 191
        assert hex_data[str(si.SensorID.ECO_SERIAL_BACKSCATTERING_440.value) + "_0"][0] == 50
        assert hex_data[str(si.SensorID.ECO_SERIAL_BACKSCATTERING_470.value) + "_0"][0] == 4130
        # assert pd.to_datetime(hex_data[str(si.SensorID.INSTRUMENT_DATE_TIME.value) + "_0"]) == datetime(
        #     2026, 10, 27, 17, 32, 3
        # )
        # print("hex data", hex_data)

    def test_read_19plus_nmea_hex(self):

        hex_data = si.read_hex_file(
            test_data / "19plus_V2_CTD_nmea_data.hex",
            si.SubModel.SBE19Plus,
            [
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
                si.SensorID.STRAIN_GAUGE_PRESSURE,
                si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
                si.SensorID.VOLTAGE_0,
                si.SensorID.VOLTAGE_1,
                si.SensorID.NMEA_LATITUDE,
                si.SensorID.NMEA_LONGITUDE,
                si.SensorID.NMEA_STATUS_AND_SIGN,
                si.SensorID.NMEA_DATE_TIME,
            ],
        )
        assert hex_data[str(si.SensorID.NMEA_LATITUDE.value)][0].item() == 48.62280000
        assert hex_data[str(si.SensorID.NMEA_LONGITUDE.value)][0].item() == -123.50002000
        assert pd.to_datetime(
            hex_data[str(si.SensorID.NMEA_DATE_TIME.value) + "_0"][0].item()
        ) == datetime(2023, 3, 18, 12, 15, 19)


class TestReadHex16plusDigiquartz:
    def test_read_16plus_hex_digiquartz(self):
        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
                si.SensorID.STRAIN_GAUGE_PRESSURE,
                si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
                si.SensorID.VOLTAGE_0,
                si.SensorID.VOLTAGE_1,
                si.SensorID.VOLTAGE_2,
                si.SensorID.VOLTAGE_3,
                si.SensorID.VOLTAGE_4,
                si.SensorID.VOLTAGE_5,
                si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE,
                si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE,
                si.SensorID.INSTRUMENT_DATE_TIME,
            ],
            si.SubModel.SBE16Plus,
        )

        columns = si.batch_convert_hex_to_dec(
            [
                "051E3C0A69C708726649CD0003000300040004000900040000640003E83273CF39"
            ],  # fathom upload
            sensor_layout,
        )

        hex_data = si._apply_transforms(columns, si.SubModel.SBE16Plus, sensor_layout)

        # outputformat=2 (raw decimal) getsamples:0,0 response: 335420, 2665.777, 553574, 1.4414, 0.0002, 0.0002, 0.0003, 0.0003, 0.0007, 0.0003, -9.999, -0.999000, 27 Oct 2026 21:08:09
        assert hex_data[str(si.SensorID.TEMPERATURE.value) + "_0"][0] == 335420
        assert round(hex_data[str(si.SensorID.CONDUCTIVITY.value) + "_0"][0], 3) == 2665.777
        assert hex_data[str(si.SensorID.STRAIN_GAUGE_PRESSURE.value) + "_0"][0] == 553574
        assert (
            round(hex_data[str(si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE.value) + "_0"][0], 4)
            == 1.4414
        )
        assert round(hex_data[str(si.SensorID.VOLTAGE_0.value)][0], 4) == 0.0002
        assert round(hex_data[str(si.SensorID.VOLTAGE_1.value)][0], 4) == 0.0002
        assert round(hex_data[str(si.SensorID.VOLTAGE_2.value)][0], 4) == 0.0003
        assert round(hex_data[str(si.SensorID.VOLTAGE_3.value)][0], 4) == 0.0003
        assert round(hex_data[str(si.SensorID.VOLTAGE_4.value)][0], 4) == 0.0007
        assert round(hex_data[str(si.SensorID.VOLTAGE_5.value)][0], 4) == 0.0003
        assert hex_data[str(si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE.value) + "_0"][0] == -9.999
        assert (
            hex_data[str(si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE.value) + "_0"][0]
            == -0.999000
        )
        assert pd.to_datetime(
            hex_data[str(si.SensorID.INSTRUMENT_DATE_TIME.value)][0]
        ) == datetime(2026, 10, 27, 21, 8, 9)


class TestReadHex39plus:
    def test_read_39plus_hex(self):
        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.INSTRUMENT_DATE_TIME,
                si.SensorID.TEMPERATURE,
                si.SensorID.STRAIN_GAUGE_PRESSURE,
                si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
            ],
            si.SubModel.SBE39Plus,
        )

        columns = si.batch_convert_hex_to_dec(
            ["32407EF51A485301A5418459"],  # fathom upload
            sensor_layout,
        )

        hex_data = si._apply_transforms(columns, si.SubModel.SBE39Plus, sensor_layout)

        # outputformat=0 (raw decimal) getsamples:0,0 response: 1722451,  107841, 33881, 18 Sep 2026, 23:00:05
        assert hex_data[str(si.SensorID.TEMPERATURE.value) + "_0"][0] == 1722451
        assert hex_data[str(si.SensorID.STRAIN_GAUGE_PRESSURE.value) + "_0"][0] == 107841
        assert (
            hex_data[str(si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE.value) + "_0"][0] == 33881
        )
        assert pd.to_datetime(
            hex_data[str(si.SensorID.INSTRUMENT_DATE_TIME.value)][0]
        ) == datetime(2026, 9, 18, 23, 0, 5)


class TestReadHexSBE911plus:
    # Expected values are from SBE Data Processing
    def test_read_911plus_hex(self):

        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.TEMPERATURE_FREQUENCY,
                si.SensorID.CONDUCTIVITY_FREQUENCY,
                si.SensorID.DIGIQUARTZ_PRESSURE,
                si.SensorID.TEMPERATURE_FREQUENCY,
                si.SensorID.CONDUCTIVITY_FREQUENCY,
                si.SensorID.VOLTAGE_0,
                si.SensorID.VOLTAGE_1,
                si.SensorID.VOLTAGE_2,
                si.SensorID.VOLTAGE_3,
                si.SensorID.VOLTAGE_4,
                si.SensorID.VOLTAGE_5,
                si.SensorID.VOLTAGE_6,
                si.SensorID.VOLTAGE_7,
                si.SensorID.SPAR_LINEAR,
                si.SensorID.NMEA_LATITUDE,
                si.SensorID.NMEA_LONGITUDE,
                si.SensorID.NMEA_STATUS_AND_SIGN,
                si.SensorID.DIGIQUARTZ_PRESSURE_TEMPERATURE,
                si.SensorID.SBE911_DIAGNOSTICS,
                si.SensorID.DATA_INTEGRITY,
                si.SensorID.INSTRUMENT_DATE_TIME,
            ],
            si.SubModel.SBE911Plus,
        )

        columns = si.batch_convert_hex_to_dec(
            [
                "122B2B19EEFC821642122BC818567B40DF5203788580976EF847110004941A26795B9280409C2353390B8868"
            ],
            sensor_layout,
        )

        hex_data = si._apply_transforms(columns, si.SubModel.SBE911Plus, sensor_layout)

        assert (
            round(hex_data[str(si.SensorID.TEMPERATURE_FREQUENCY.value) + "_0"][0], 3) == 4651.168
        )
        assert (
            round(hex_data[str(si.SensorID.CONDUCTIVITY_FREQUENCY.value) + "_0"][0], 3) == 6638.984
        )
        assert (
            round(hex_data[str(si.SensorID.DIGIQUARTZ_PRESSURE.value) + "_0"][0], 3) == 33302.258
        )
        assert (
            round(hex_data[str(si.SensorID.TEMPERATURE_FREQUENCY.value) + "_1"][0], 3) == 4651.781
        )
        assert (
            round(hex_data[str(si.SensorID.CONDUCTIVITY_FREQUENCY.value) + "_1"][0], 3) == 6230.480
        )
        assert round(hex_data[str(si.SensorID.VOLTAGE_0.value)][0], 4) == 3.7338
        assert round(hex_data[str(si.SensorID.VOLTAGE_1.value)][0], 4) == 0.2112
        assert round(hex_data[str(si.SensorID.VOLTAGE_2.value)][0], 4) == 4.9328
        assert round(hex_data[str(si.SensorID.VOLTAGE_3.value)][0], 4) == 2.3370
        assert round(hex_data[str(si.SensorID.VOLTAGE_4.value)][0], 4) == 2.4884
        assert round(hex_data[str(si.SensorID.VOLTAGE_5.value)][0], 4) == 2.6777
        assert round(hex_data[str(si.SensorID.VOLTAGE_6.value)][0], 4) == 0.1502
        assert round(hex_data[str(si.SensorID.VOLTAGE_7.value)][0], 4) == 2.7912
        assert round(hex_data[str(si.SensorID.SPAR_LINEAR.value) + "_0"][0], 5) == 1.43101
        assert hex_data[str(si.SensorID.NMEA_LATITUDE.value)][0] == 34.2757
        assert hex_data[str(si.SensorID.NMEA_LONGITUDE.value)][0] == -120.0256
        # Status nibble 0b0011: pump on, no bottom contact (pump and bottom contact match SBE
        # Data Processing; Fathom read the bits most significant first)
        assert int(hex_data[str(si.SensorID.SBE911_PUMP_STATUS.value)][0]) == 1
        assert int(hex_data[str(si.SensorID.SBE911_BOTTOM_CONTACT_STATUS.value)][0]) == 1
        assert int(hex_data[str(si.SensorID.SBE911_CONFIRM_STATUS.value)][0]) == 0
        assert int(hex_data[str(si.SensorID.SBE911_MODEM_STATUS.value)][0]) == 0
        assert int(hex_data[str(si.SensorID.DATA_INTEGRITY.value)][0]) == 83
        assert pd.to_datetime(
            hex_data[str(si.SensorID.INSTRUMENT_DATE_TIME.value)][0]
        ) == datetime(2025, 7, 28, 23, 43, 53)


class TestReadHexSBE911PlusStatusBits:
    # 5 frequencies, 4 voltage words, pressure sensor temperature, status, modulo count
    enabled_sensor_ids: ClassVar[list[tuple[si.SensorID, str, int]]] = si._build_hex_sensor_layout(
        [
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.DIGIQUARTZ_PRESSURE,
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.VOLTAGE_0,
            si.SensorID.VOLTAGE_1,
            si.SensorID.VOLTAGE_2,
            si.SensorID.VOLTAGE_3,
            si.SensorID.VOLTAGE_4,
            si.SensorID.VOLTAGE_5,
            si.SensorID.VOLTAGE_6,
            si.SensorID.VOLTAGE_7,
            si.SensorID.DIGIQUARTZ_PRESSURE_TEMPERATURE,
            si.SensorID.SBE911_DIAGNOSTICS,
            si.SensorID.DATA_INTEGRITY,
        ],
        si.SubModel.SBE911Plus,
    )

    def scan(self, nibble: int) -> str:
        return "0" * 30 + "0" * 24 + "ABC" + f"{nibble:X}" + "6C"

    def read_scan(self, nibble: int) -> dict[str, np.ndarray]:
        columns = si.batch_convert_hex_to_dec([self.scan(nibble)], self.enabled_sensor_ids)
        return si._apply_transforms(columns, si.SubModel.SBE911Plus, self.enabled_sensor_ids)

    @pytest.mark.parametrize("nibble", range(16))
    def test_bits_read_least_significant_first(self, nibble):
        result = self.read_scan(nibble)
        assert result[str(si.SensorID.SBE911_PUMP_STATUS.value)][0] == nibble & 1
        assert result[str(si.SensorID.SBE911_BOTTOM_CONTACT_STATUS.value)][0] == (nibble >> 1) & 1
        assert result[str(si.SensorID.SBE911_CONFIRM_STATUS.value)][0] == (nibble >> 2) & 1
        assert result[str(si.SensorID.SBE911_MODEM_STATUS.value)][0] == (nibble >> 3) & 1
        assert result[str(si.SensorID.DIGIQUARTZ_PRESSURE_TEMPERATURE.value) + "_0"][0] == 0xABC
        assert result[str(si.SensorID.DATA_INTEGRITY.value)][0] == 0x6C

    @pytest.mark.parametrize(
        "nibble, pump, confirm",
        [
            (0b0010, 0, 0),  # deck test: pump off
            (0b0011, 1, 0),  # in the water: pump on
            (0b0111, 1, 1),  # bottle firing
        ],
    )
    def test_status_seen_in_real_casts(self, nibble, pump, confirm):
        result = self.read_scan(nibble)
        assert result[str(si.SensorID.SBE911_PUMP_STATUS.value)][0] == pump
        assert result[str(si.SensorID.SBE911_CONFIRM_STATUS.value)][0] == confirm
        # no bottom contact, modem carrier detected
        assert result[str(si.SensorID.SBE911_BOTTOM_CONTACT_STATUS.value)][0] == 1
        assert result[str(si.SensorID.SBE911_MODEM_STATUS.value)][0] == 0


class TestReadHexSeaFET2:
    def test_read_shallow_seaFET2_hex(self):

        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.SEAFET_PH_EXTERNAL,
                si.SensorID.SEAFET_PH_INTERNAL,
                si.SensorID.SEAFET_TEMPERATURE,
                si.SensorID.PH_VK,
                si.SensorID.PH_IB,
                si.SensorID.PH_IK,
                si.SensorID.RELATIVE_HUMIDITY,
                si.SensorID.INTERNAL_TEMPERATURE,
                si.SensorID.INSTRUMENT_DATE_TIME,
                si.SensorID.ERROR_FLAG,
            ],
            si.SubModel.SeaFET2,
        )

        columns = si.batch_convert_hex_to_dec(
            ["470F0245403C03884649C5CC7FD8357FF109FFF5D8327403BA0000"],
            sensor_layout,
        )

        hex_data = si._apply_transforms(columns, si.SubModel.SeaFET2, sensor_layout)

        # outputformat=0 (raw decimal) getsamples:1,1 response: SEAFET00391,2026-10-28T00:52:10, 0000, 4656898, 4538428,  231494, 4834764, 8378421, 8384777, 23936, 65520
        assert hex_data[str(si.SensorID.SEAFET_PH_EXTERNAL.value) + "_0"] == 4656898
        assert hex_data[str(si.SensorID.SEAFET_PH_INTERNAL.value) + "_0"] == 4538428
        assert hex_data[str(si.SensorID.SEAFET_TEMPERATURE.value) + "_0"] == 231494
        assert hex_data[str(si.SensorID.PH_VK.value) + "_0"] == 4834764
        assert hex_data[str(si.SensorID.PH_IB.value) + "_0"] == 8378421
        assert hex_data[str(si.SensorID.PH_IK.value) + "_0"] == 8384777
        assert hex_data[str(si.SensorID.RELATIVE_HUMIDITY.value) + "_0"] == 65520
        assert hex_data[str(si.SensorID.INTERNAL_TEMPERATURE.value) + "_0"] == 23936
        assert hex_data[str(si.SensorID.INSTRUMENT_DATE_TIME.value)] == datetime(
            2026, 10, 28, 0, 52, 10
        )
        assert hex_data[str(si.SensorID.ERROR_FLAG.value) + "_0"] == 0000


class TestReadHexSeapHOx:
    def test_read_shallow_seaphox_hex(self):

        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
                si.SensorID.STRAIN_GAUGE_PRESSURE,
                si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
                si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE,
                si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE,
                si.SensorID.SEAFET_PH_EXTERNAL,
                si.SensorID.SEAFET_PH_INTERNAL,
                si.SensorID.SEAFET_TEMPERATURE,
                si.SensorID.PH_VK,
                si.SensorID.PH_IB,
                si.SensorID.PH_IK,
                si.SensorID.RELATIVE_HUMIDITY,
                si.SensorID.INTERNAL_TEMPERATURE,
                si.SensorID.INSTRUMENT_DATE_TIME,
                si.SensorID.ERROR_FLAG,
            ],
            si.SubModel.SeapHox2,
        )

        columns = si.batch_convert_hex_to_dec(
            [
                "0396ED0A3EB708738908922963501869FC470F8D4541F4038B7049C8187FD7B17FF088FFF5DA32740BB30000"
            ],
            sensor_layout,
        )

        hex_data = si._apply_transforms(columns, si.SubModel.SeapHox2, sensor_layout)

        #                                                       frame       date time            error  T       vrs_ext  vrs_int   ph_temp vk       ib       ik        p        pt    c         ox_ph   ox_t      it     rh
        # outputformat=0 (raw decimal) getsamples:1,1 response: SSPHOX00391,2026-10-28T01:26:11, 0000,  235245, 4657037, 4538868,  232304, 4835352, 8378289, 8384648,  553865,  2194, 2622.715, 17.124, 0.599996, 23968, 65520
        assert hex_data[str(si.SensorID.TEMPERATURE.value) + "_0"] == 235245
        assert round(hex_data[str(si.SensorID.CONDUCTIVITY.value) + "_0"][0], 3) == 2622.715
        assert hex_data[str(si.SensorID.STRAIN_GAUGE_PRESSURE.value) + "_0"] == 553865
        assert hex_data[str(si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE.value) + "_0"] == 2194
        assert (
            round(hex_data[str(si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE.value) + "_0"][0], 3)
            == 17.124
        )
        assert (
            round(hex_data[str(si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE.value) + "_0"][0], 6)
            == 0.599996
        )

        assert hex_data[str(si.SensorID.SEAFET_PH_EXTERNAL.value) + "_0"] == 4657037
        assert hex_data[str(si.SensorID.SEAFET_PH_INTERNAL.value) + "_0"] == 4538868
        assert hex_data[str(si.SensorID.SEAFET_TEMPERATURE.value) + "_0"] == 232304
        assert hex_data[str(si.SensorID.PH_VK.value) + "_0"] == 4835352
        assert hex_data[str(si.SensorID.PH_IB.value) + "_0"] == 8378289
        assert hex_data[str(si.SensorID.PH_IK.value) + "_0"] == 8384648
        assert hex_data[str(si.SensorID.RELATIVE_HUMIDITY.value) + "_0"] == 65520
        assert hex_data[str(si.SensorID.INTERNAL_TEMPERATURE.value) + "_0"] == 23968
        assert hex_data[str(si.SensorID.INSTRUMENT_DATE_TIME.value)] == datetime(
            2026, 10, 28, 1, 26, 11
        )
        assert hex_data[str(si.SensorID.ERROR_FLAG.value) + "_0"] == 0000


class TestReadpHyre:
    # The following expected values were output directly by a pHyre with the TSS command and
    # outputformat=0. The samples were then uploaded using the uploaddata command in terminal.
    @pytest.mark.parametrize(
        "hex_segment, date, event, ph_temperature_external, ph_temperature_internal, "
        "vrs_external, vrs_internal, vk, ib, ik",
        [
            (
                "4FB8A04FB3290AA3EE0AA42258D2A357994E99004B326176670008",
                "2026-10-13T23:08:23",
                8,
                697326,
                697378,
                5224608,
                5223209,
                5821091,
                5740878,
                10027083,
            ),
            (
                "4FB8A24FB3250AA3D50AA42258D28D57986C98FD553261766B0008",
                "2026-10-13T23:08:27",
                8,
                697301,
                697378,
                5224610,
                5223205,
                5821069,
                5740652,
                10026325,
            ),
            (
                "4FB8C44FB3410AA3E90AA41F58D27F57970D98FFCE3261766E0008",
                "2026-10-13T23:08:30",
                8,
                697321,
                697375,
                5224644,
                5223233,
                5821055,
                5740301,
                10026958,
            ),
            # Below is test data provided by Adam N
            (
                "6291E06082EE05DED205C7FE681A7D7FEC287FF4823232B3AC0000",
                "2026-09-08T11:53:16",
                0,
                384722,
                378878,
                6459872,
                6324974,
                6822525,
                8383528,
                8385666,
            ),
        ],
    )
    def test_read_phyre_hex(
        self,
        hex_segment,
        date,
        event,
        ph_temperature_external,
        ph_temperature_internal,
        vrs_external,
        vrs_internal,
        vk,
        ib,
        ik,
    ):

        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.PHYRE_PH_EXTERNAL,
                si.SensorID.PHYRE_PH_INTERNAL,
                si.SensorID.PHYRE_TEMPERATURE_EXTERNAL,
                si.SensorID.PHYRE_TEMPERATURE_INTERNAL,
                si.SensorID.PH_VK,
                si.SensorID.PH_IB,
                si.SensorID.PH_IK,
                si.SensorID.INSTRUMENT_DATE_TIME,
                si.SensorID.ERROR_FLAG,
            ],
            si.SubModel.pHyre,
        )

        columns = si.batch_convert_hex_to_dec(
            [hex_segment],
            sensor_layout,
        )

        result = si._apply_transforms(columns, si.SubModel.pHyre, sensor_layout)

        assert result[str(si.SensorID.PHYRE_PH_EXTERNAL.value) + "_0"] == vrs_external
        assert result[str(si.SensorID.PHYRE_PH_INTERNAL.value) + "_0"] == vrs_internal
        assert (
            result[str(si.SensorID.PHYRE_TEMPERATURE_EXTERNAL.value) + "_0"]
            == ph_temperature_external
        )
        assert (
            result[str(si.SensorID.PHYRE_TEMPERATURE_INTERNAL.value) + "_0"]
            == ph_temperature_internal
        )
        assert result[str(si.SensorID.PH_VK.value) + "_0"] == vk
        assert result[str(si.SensorID.PH_IB.value) + "_0"] == ib
        assert result[str(si.SensorID.PH_IK.value) + "_0"] == ik
        assert result[str(si.SensorID.INSTRUMENT_DATE_TIME.value)] == datetime.fromisoformat(date)
        assert result[str(si.SensorID.ERROR_FLAG.value) + "_0"] == event


class TestReadpHyreCAT:
    # The following expected values were output directly by a pHyreCAT with the TSS command and
    # outputformat=0. The samples were then uploaded using the uploaddata command in terminal.
    @pytest.mark.parametrize(
        "hex_segment, date, event, ph_temperature_external, ph_temperature_internal, "
        "vrs_external, vrs_internal, vk, ib, ik, "
        "temperature, conductivity, pressure, pressure_temp, ox_phase, ox_temp",
        [
            (
                "0381280A3EFF08054E0A9428FE24186A084FB8CA4FB3490AA3DA0AA40C58CEDC5799E49902D132AD7C7A0008",
                "2026-12-10T15:06:34",
                8,
                697306,
                697356,
                5224650,
                5223241,
                5820124,
                5741028,
                10027729,
                229672,
                671487 / 256,
                525646,
                2708,
                2686500 / 100000 - 10,
                1600008 / 1000000 - 1,
            ),
            (
                "0381250A3EFD08054C0A9728FC301869FA4FB9054FB3430AA3DA0AA40C58CF0D57982A99018732AD7C810008",
                "2026-12-10T15:06:41",
                8,
                697306,
                697356,
                5224709,
                5223235,
                5820173,
                5740586,
                10027399,
                229669,
                671485 / 256,
                525644,
                2711,
                2686000 / 100000 - 10,
                1599994 / 1000000 - 1,
            ),
            (
                "0381200A3EFD08054E0A9628FE24186A0C4FB8CD4FB3210AA3DA0AA41658CF1757985499013232AD7C880008",
                "2026-12-10T15:06:48",
                8,
                697306,
                697366,
                5224653,
                5223201,
                5820183,
                5740628,
                10027314,
                229664,
                671485 / 256,
                525646,
                2710,
                2686500 / 100000 - 10,
                1600012 / 1000000 - 1,
            ),
        ],
    )
    def test_read_phyre_cat_hex(
        self,
        hex_segment,
        date,
        event,
        ph_temperature_external,
        ph_temperature_internal,
        vrs_external,
        vrs_internal,
        vk,
        ib,
        ik,
        temperature,
        conductivity,
        pressure,
        pressure_temp,
        ox_phase,
        ox_temp,
    ):

        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
                si.SensorID.STRAIN_GAUGE_PRESSURE,
                si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
                si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE,
                si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE,
                si.SensorID.PHYRE_PH_EXTERNAL,
                si.SensorID.PHYRE_PH_INTERNAL,
                si.SensorID.PHYRE_TEMPERATURE_EXTERNAL,
                si.SensorID.PHYRE_TEMPERATURE_INTERNAL,
                si.SensorID.PH_VK,
                si.SensorID.PH_IB,
                si.SensorID.PH_IK,
                si.SensorID.INSTRUMENT_DATE_TIME,
                si.SensorID.ERROR_FLAG,
            ],
            si.SubModel.pHyreCAT,
        )

        columns = si.batch_convert_hex_to_dec(
            [hex_segment],
            sensor_layout,
        )

        result = si._apply_transforms(columns, si.SubModel.pHyreCAT, sensor_layout)

        assert result[str(si.SensorID.TEMPERATURE.value) + "_0"] == temperature
        assert result[str(si.SensorID.CONDUCTIVITY.value) + "_0"] == conductivity
        assert result[str(si.SensorID.STRAIN_GAUGE_PRESSURE.value) + "_0"] == pressure
        assert (
            result[str(si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE.value) + "_0"]
            == pressure_temp
        )
        assert result[str(si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE.value) + "_0"] == ox_phase
        assert result[str(si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE.value) + "_0"] == ox_temp
        assert result[str(si.SensorID.PHYRE_PH_EXTERNAL.value) + "_0"] == vrs_external
        assert result[str(si.SensorID.PHYRE_PH_INTERNAL.value) + "_0"] == vrs_internal
        assert (
            result[str(si.SensorID.PHYRE_TEMPERATURE_EXTERNAL.value) + "_0"]
            == ph_temperature_external
        )
        assert (
            result[str(si.SensorID.PHYRE_TEMPERATURE_INTERNAL.value) + "_0"]
            == ph_temperature_internal
        )
        assert result[str(si.SensorID.PH_VK.value) + "_0"] == vk
        assert result[str(si.SensorID.PH_IB.value) + "_0"] == ib
        assert result[str(si.SensorID.PH_IK.value) + "_0"] == ik

        assert result[str(si.SensorID.INSTRUMENT_DATE_TIME.value)] == datetime.fromisoformat(date)
        assert result[str(si.SensorID.ERROR_FLAG.value) + "_0"] == event


class TestReadHexNoDataRows:
    def test_read_hex_file_without_scans(self, tmp_path):
        """A .hex file whose header is not followed by any scans gives an empty dataset."""
        filepath = tmp_path / "header_only.hex"
        filepath.write_text("* Sea-Bird SBE19plus Data File:\n*END*\n")
        raw = si.read_hex_file(filepath, si.SubModel.SBE19Plus, [])
        assert len(raw.data_vars) == 0


class TestReadHexSensorLayout:
    def test_sensor_id_value_is_used_in_key(self):
        sensor_layout = si._build_hex_sensor_layout(
            [si.SensorID.SBE43_DISSOLVED_OXYGEN],
            si.SubModel.SBE19Plus,
        )

        assert sensor_layout[0][1] == "38_0"

    def test_batch_convert_hex_by_sensor_layout(self):
        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
                si.SensorID.TEMPERATURE,
            ],
            si.SubModel.SBE37SM,
        )

        result = si.batch_convert_hex_to_dec(["000001000002000003"], sensor_layout)

        assert {key: values.tolist() for key, values in result.items()} == {
            f"{si.SensorID.TEMPERATURE.value}_0": [1],
            f"{si.SensorID.CONDUCTIVITY.value}_0": [2],
            f"{si.SensorID.TEMPERATURE.value}_1": [3],
        }

    def test_interleaved_replicates(self):
        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
            ],
            si.SubModel.SBE37SM,
        )
        columns = si.batch_convert_hex_to_dec(["000001000100000002000200"], sensor_layout)
        result = si._apply_transforms(columns, si.SubModel.SBE37SM, sensor_layout)

        assert {key: values.tolist() for key, values in result.items()} == {
            f"{si.SensorID.TEMPERATURE.value}_0": [1],
            f"{si.SensorID.CONDUCTIVITY.value}_0": [1],
            f"{si.SensorID.TEMPERATURE.value}_1": [2],
            f"{si.SensorID.CONDUCTIVITY.value}_1": [2],
        }
        assert list(result) == [
            f"{si.SensorID.TEMPERATURE.value}_0",
            f"{si.SensorID.CONDUCTIVITY.value}_0",
            f"{si.SensorID.TEMPERATURE.value}_1",
            f"{si.SensorID.CONDUCTIVITY.value}_1",
        ]

    def test_nmea_coordinates_with_status(self):
        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.NMEA_LATITUDE,
                si.SensorID.NMEA_LONGITUDE,
                si.SensorID.NMEA_STATUS_AND_SIGN,
            ],
            si.SubModel.SBE19Plus,
        )
        columns = si.batch_convert_hex_to_dec(["00000100000240"], sensor_layout)
        result = si._apply_transforms(columns, si.SubModel.SBE19Plus, sensor_layout)
        expected = {
            str(si.SensorID.NMEA_LATITUDE.value): [0.00002],
            str(si.SensorID.NMEA_LONGITUDE.value): [-0.00004],
        }
        for key, values in result.items():
            np.testing.assert_allclose(values, expected[key])

    def test_file_builds_layout_once(self, tmp_path, monkeypatch):
        filepath = tmp_path / "replicates.hex"
        filepath.write_text("*END*\n000001000002\n000003000004\n")
        sensor_ids = [si.SensorID.TEMPERATURE] * 2
        build_layout = si._build_hex_sensor_layout
        layouts = []

        def track_layout(enabled_sensor_ids, sub_model):
            layout = build_layout(enabled_sensor_ids, sub_model)
            layouts.append(layout)
            return layout

        monkeypatch.setattr(si, "_build_hex_sensor_layout", track_layout)
        dataset = si.read_hex_file(filepath, si.SubModel.SBE19Plus, sensor_ids)

        assert len(layouts) == 1
        assert list(dataset.data_vars) == [
            f"{si.SensorID.TEMPERATURE.value}_0",
            f"{si.SensorID.TEMPERATURE.value}_1",
        ]
        assert dataset[f"{si.SensorID.TEMPERATURE.value}_0"].values.tolist() == [1, 3]
        assert dataset[f"{si.SensorID.TEMPERATURE.value}_1"].values.tolist() == [2, 4]
        assert sensor_ids == [si.SensorID.TEMPERATURE] * 2

    def test_clipped_scan(self):
        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
                si.SensorID.TEMPERATURE,
            ],
            si.SubModel.SBE37SM,
        )

        result = si.batch_convert_hex_to_dec(
            [
                "000001000002000003",
                "00000100000200",  # clipped scan, from bad data transfer
                "000001000002000003",
            ],
            sensor_layout,
        )

        expected = {
            f"{si.SensorID.TEMPERATURE.value}_0": [1, np.nan, 1],
            f"{si.SensorID.CONDUCTIVITY.value}_0": [2, np.nan, 2],
            f"{si.SensorID.TEMPERATURE.value}_1": [3, np.nan, 3],
        }
        for key, values in result.items():
            np.testing.assert_equal(values, expected[key])

    def test_extended_scan(self):
        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
                si.SensorID.TEMPERATURE,
            ],
            si.SubModel.SBE37SM,
        )

        result = si.batch_convert_hex_to_dec(
            [
                "000001000002000003",
                "00000100000200000300",  # scan that ended up with extra characters from bad data transfer
                "000001000002000003",
            ],
            sensor_layout,
        )

        expected = {
            f"{si.SensorID.TEMPERATURE.value}_0": [1, np.nan, 1],
            f"{si.SensorID.CONDUCTIVITY.value}_0": [2, np.nan, 2],
            f"{si.SensorID.TEMPERATURE.value}_1": [3, np.nan, 3],
        }
        for key, values in result.items():
            np.testing.assert_equal(values, expected[key])

    # the characters just outside 0-9 and A-F, plus a space, a letter and one that isn't ASCII
    @pytest.mark.parametrize("character", ["/", ":", "@", "G", " ", "z", "é"])
    def test_non_hex_character(self, character):
        sensor_layout = si._build_hex_sensor_layout(
            [si.SensorID.TEMPERATURE, si.SensorID.CONDUCTIVITY], si.SubModel.SBE37SM
        )

        result = si.batch_convert_hex_to_dec(
            [
                "09afAF000002",
                f"0000{character}1000002",
                "00000100000200",  # a longer scan must not affect the valid ones
                "000001000002",
            ],
            sensor_layout,
        )

        expected = {
            f"{si.SensorID.TEMPERATURE.value}_0": [0x09AFAF, np.nan, np.nan, 1],
            f"{si.SensorID.CONDUCTIVITY.value}_0": [2, np.nan, np.nan, 2],
        }
        assert list(result) == list(expected)
        for key, values in result.items():
            np.testing.assert_equal(values, expected[key])

    def test_short_sensor_layout(self):
        # test if error is thrown when the sensor_layout is short (missing a sensor)
        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
            ],
            si.SubModel.SBE37SM,
        )

        with pytest.raises(ValueError, match="Sensor layout expects 12 hex characters"):
            si.batch_convert_hex_to_dec(["000001000002000003"], sensor_layout)

    def test_long_sensor_layout(self):
        # test if error is thrown when the sensor_layout is long (extra sensor)
        sensor_layout = si._build_hex_sensor_layout(
            [
                si.SensorID.TEMPERATURE,
                si.SensorID.CONDUCTIVITY,
                si.SensorID.STRAIN_GAUGE_PRESSURE,
                si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
            ],
            si.SubModel.SBE37SM,
        )

        with pytest.raises(ValueError, match="Sensor layout expects 22 hex characters"):
            si.batch_convert_hex_to_dec(["000001000002000003"], sensor_layout)


class TestReadHexFileClippedScan:
    @pytest.mark.parametrize(
        "file_name, sub_model, sensor_ids",
        [
            (
                "19plus_V2_CTD_nmea_data.hex",
                si.SubModel.SBE19Plus,
                [
                    si.SensorID.TEMPERATURE,
                    si.SensorID.CONDUCTIVITY,
                    si.SensorID.STRAIN_GAUGE_PRESSURE,
                    si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
                    si.SensorID.VOLTAGE_0,
                    si.SensorID.VOLTAGE_1,
                    si.SensorID.NMEA_LATITUDE,
                    si.SensorID.NMEA_LONGITUDE,
                    si.SensorID.NMEA_STATUS_AND_SIGN,
                    si.SensorID.NMEA_DATE_TIME,
                ],
            ),
            (
                "911plus_2401002.hex",
                si.SubModel.SBE911Plus,
                [
                    si.SensorID.TEMPERATURE,
                    si.SensorID.CONDUCTIVITY,
                    si.SensorID.DIGIQUARTZ_PRESSURE,
                    si.SensorID.TEMPERATURE,
                    si.SensorID.CONDUCTIVITY,
                    si.SensorID.VOLTAGE_0,
                    si.SensorID.VOLTAGE_1,
                    si.SensorID.VOLTAGE_2,
                    si.SensorID.VOLTAGE_3,
                    si.SensorID.VOLTAGE_4,
                    si.SensorID.VOLTAGE_5,
                    si.SensorID.VOLTAGE_6,
                    si.SensorID.VOLTAGE_7,
                    si.SensorID.SPAR_LINEAR,
                    si.SensorID.NMEA_LATITUDE,
                    si.SensorID.NMEA_LONGITUDE,
                    si.SensorID.NMEA_STATUS_AND_SIGN,
                    si.SensorID.DIGIQUARTZ_PRESSURE_TEMPERATURE,
                    si.SensorID.SBE911_DIAGNOSTICS,
                    si.SensorID.DATA_INTEGRITY,
                    si.SensorID.INSTRUMENT_DATE_TIME,
                ],
            ),
            (
                "SBE37SMP-ODO-RS232_03711459_2023_08_11.hex",
                si.SubModel.SBE37SMPODO,
                [
                    si.SensorID.TEMPERATURE,
                    si.SensorID.CONDUCTIVITY,
                    si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE,
                    si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE,
                    si.SensorID.STRAIN_GAUGE_PRESSURE,
                    si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
                    si.SensorID.INSTRUMENT_DATE_TIME,
                ],
            ),
        ],
    )
    def test_sample_files(self, tmp_path, file_name, sub_model, sensor_ids):
        lines = (test_data / file_name).read_text().splitlines()
        first_scan = next(n for n, line in enumerate(lines) if line.startswith("*END*")) + 1
        self.check_clipped_scan(
            tmp_path, lines[first_scan : first_scan + 5], sub_model, sensor_ids
        )

    def test_humidity_and_internal_temperature(self, tmp_path):
        # these are shifted left 4 bits, which also needs integers
        self.check_clipped_scan(
            tmp_path,
            ["123456", "123457", "123458", "123459", "12345A"],
            si.SubModel.SeapHox2,
            [si.SensorID.RELATIVE_HUMIDITY, si.SensorID.INTERNAL_TEMPERATURE],
        )

    @staticmethod
    def check_clipped_scan(tmp_path, scans, sub_model, sensor_ids):
        """Clips the third scan. It should be NaN and the others unchanged."""
        file_path = tmp_path / "scans.hex"
        file_path.write_text("\n".join(["*END*", *scans]))
        expected = si.read_hex_file(file_path, sub_model, sensor_ids)

        scans = [*scans[:2], scans[2][:-4], *scans[3:]]
        file_path.write_text("\n".join(["*END*", *scans]))
        result = si.read_hex_file(file_path, sub_model, sensor_ids)

        assert list(result) == list(expected)
        for key in result:
            assert result[key].isnull().values.tolist() == [False, False, True, False, False]
            valid = [0, 1, 3, 4]
            np.testing.assert_array_equal(result[key][valid], expected[key][valid])


class TestReadHexFileSpeed:
    def test_read_911plus_hex_file_speed(self):
        sensor_ids = [
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.DIGIQUARTZ_PRESSURE,
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.VOLTAGE_0,
            si.SensorID.VOLTAGE_1,
            si.SensorID.VOLTAGE_2,
            si.SensorID.VOLTAGE_3,
            si.SensorID.VOLTAGE_4,
            si.SensorID.VOLTAGE_5,
            si.SensorID.VOLTAGE_6,
            si.SensorID.VOLTAGE_7,
            si.SensorID.SPAR_LINEAR,
            si.SensorID.NMEA_LATITUDE,
            si.SensorID.NMEA_LONGITUDE,
            si.SensorID.NMEA_STATUS_AND_SIGN,
            si.SensorID.DIGIQUARTZ_PRESSURE_TEMPERATURE,
            si.SensorID.SBE911_DIAGNOSTICS,
            si.SensorID.DATA_INTEGRITY,
            si.SensorID.INSTRUMENT_DATE_TIME,
        ]

        start = time.perf_counter()
        dataset = si.read_hex_file(
            test_data / "911plus_2401002.hex", si.SubModel.SBE911Plus, sensor_ids
        )
        elapsed = time.perf_counter() - start

        scans = dataset.sizes["scan"]
        # print(
        #     f"read_hex_file: {scans} scans in {elapsed:.3f}s ({elapsed / scans * 1e6:.1f} us/scan)"
        # )
        assert scans == 18926
        assert elapsed < 1  # seconds
        assert not dataset[f"{si.SensorID.TEMPERATURE.value}_0"].isnull().any()


class TestReadStatusSign:
    def test_reads_sign_bits_from_numpy_array(self):
        signs = si.read_status_sign(np.array([0x00, 0x80, 0x40, 0xC0]))

        assert np.array_equal(signs[0], [1, -1, 1, -1])
        assert np.array_equal(signs[1], [1, 1, -1, -1])


class TestReadHexFile:
    def test_read_hex_file(self):
        sensor_ids = [
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE,
            si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
            si.SensorID.INSTRUMENT_DATE_TIME,
        ]

        start = time.perf_counter()
        dataset = si.read_hex_file(
            test_data / "SBE37SMP-ODO-RS232_03711459_2023_08_11.hex",
            si.SubModel.SBE37SMPODO,
            sensor_ids,
        )
        elapsed = time.perf_counter() - start

        scans = dataset.sizes["scan"]
        # print(
        #     f"read_hex_file: {scans} scans in {elapsed:.3f}s ({elapsed / scans * 1e6:.1f} us/scan)"
        # )
        assert scans == 15
        assert elapsed < 0.1  # seconds
        assert not dataset[f"{si.SensorID.TEMPERATURE.value}_0"].isnull().any()

    def test_corrupt_byte(self, tmp_path):
        file_path = tmp_path / "scans.hex"
        file_path.write_bytes(b"*END*\n000001000002\n0000\xff1000002\n000003000004\n")

        dataset = si.read_hex_file(
            file_path,
            si.SubModel.SBE37SM,
            [si.SensorID.TEMPERATURE, si.SensorID.STRAIN_GAUGE_PRESSURE],
        )

        temperature = dataset[f"{si.SensorID.TEMPERATURE.value}_0"].values
        np.testing.assert_equal(temperature, [1, np.nan, 3])


class TestHexFromDecimal:
    def test_37SMP(self):
        raw_decimal = "225392,  2579.801, 524623, 2739,  09 Sep 2024, 20:50:35"
        enabled_sensors = [
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.STRAIN_GAUGE_PRESSURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
            si.SensorID.INSTRUMENT_DATE_TIME,
        ]

        hex_data = si.create_hex_from_decimal(si.SubModel.SBE37SMP, raw_decimal, enabled_sensors)

        assert hex_data == "0370700A13CD08014F0AB32E721C1B"

    def test_37SMP_no_pressure(self):
        raw_decimal = "225392,  2579.801,  09 Sep 2024, 20:50:35"
        enabled_sensors = [
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.INSTRUMENT_DATE_TIME,
        ]

        hex_data = si.create_hex_from_decimal(si.SubModel.SBE37SMP, raw_decimal, enabled_sensors)

        assert hex_data == "0370700A13CD2E721C1B"

    def test_37SMPODO(self):
        raw_decimal = "225392,  2579.801, 524623, 2739, 16.969, 0.596183,  09 Sep 2024, 20:50:35"
        enabled_sensors = [
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE,
            si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
            si.SensorID.INSTRUMENT_DATE_TIME,
        ]

        hex_data = si.create_hex_from_decimal(
            si.SubModel.SBE37SMPODO, raw_decimal, enabled_sensors
        )

        assert hex_data == "0370700A13CD2926C4185B1708014F0AB32E721C1B"

    def test_39plus(self):
        raw_decimal = "1777930,   93475, 33231, 09 Sep 2024, 20:50:35"
        enabled_sensors = [
            si.SensorID.TEMPERATURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
            si.SensorID.INSTRUMENT_DATE_TIME,
        ]

        hex_data = si.create_hex_from_decimal(si.SubModel.SBE39Plus, raw_decimal, enabled_sensors)

        assert hex_data == "2E721C1B1B210A016D2381CF"

    def test_39plus_no_pressure(self):
        raw_decimal = "1777930, 09 Sep 2024, 20:50:35"
        enabled_sensors = [
            si.SensorID.TEMPERATURE,
            si.SensorID.INSTRUMENT_DATE_TIME,
        ]

        hex_data = si.create_hex_from_decimal(si.SubModel.SBE39Plus, raw_decimal, enabled_sensors)

        assert hex_data == "2E721C1B1B210A"

    def test_hydroCAT(self):
        raw_decimal = "HCAT03720842,248047,  2691.754, 553598, 2379,  16 Jul 2025, 22:13:41"
        enabled_sensors = [
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.STRAIN_GAUGE_PRESSURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
            si.SensorID.INSTRUMENT_DATE_TIME,
        ]

        hex_data = si.create_hex_from_decimal(si.SubModel.HydroCAT, raw_decimal, enabled_sensors)

        assert hex_data == "03C8EF0A83C108727E094B300AE095"

    def test_hydroCAT_ODO(self):
        raw_decimal = "HCAT03711459,232753,  2579.801, 524624, 2721, 17.074, 0.610814,  17 Jul 2025, 19:42:56"
        enabled_sensors = [
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE,
            si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
            si.SensorID.INSTRUMENT_DATE_TIME,
        ]

        hex_data = si.create_hex_from_decimal(si.SubModel.HydroCAT, raw_decimal, enabled_sensors)

        assert hex_data == "038D310A13CD294FC818943E0801500AA1300C0EC0"

    def test_seaFET(self):
        raw_decimal = "SEAFET00107,2024-11-20T16:03:34, 0108, 14321946, 10945430, 4294967295,       0, 16777215, 13358363, 25032, 31852"
        enabled_sensors = [
            si.SensorID.SEAFET_PH_EXTERNAL,
            si.SensorID.SEAFET_PH_INTERNAL,
            si.SensorID.SEAFET_TEMPERATURE,
            si.SensorID.PH_VK,
            si.SensorID.PH_IB,
            si.SensorID.PH_IK,
            si.SensorID.RELATIVE_HUMIDITY,
            si.SensorID.INTERNAL_TEMPERATURE,
            si.SensorID.INSTRUMENT_DATE_TIME,
            si.SensorID.ERROR_FLAG,
        ]

        hex_data = si.create_hex_from_decimal(si.SubModel.SeaFET2, raw_decimal, enabled_sensors)

        assert hex_data == "DA891AA70396FFFFFF000000FFFFFFCBD51B7C661C2ED0C4D60108"

    def test_shallow_seapHOx(self):
        raw_decimal = "SSPHOX00107,2024-11-26T00:01:47, 0108,  251681, 14324951, 10596575, 16777215,       0, 16777215, 13276765,  527043,  1492, 2593.434, 17.119, 0.620930, 25488, 31792"
        enabled_sensors = [
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.STRAIN_GAUGE_PRESSURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
            si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE,
            si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE,
            si.SensorID.SEAFET_PH_EXTERNAL,
            si.SensorID.SEAFET_PH_INTERNAL,
            si.SensorID.SEAFET_TEMPERATURE,
            si.SensorID.PH_VK,
            si.SensorID.PH_IB,
            si.SensorID.PH_IK,
            si.SensorID.RELATIVE_HUMIDITY,
            si.SensorID.INTERNAL_TEMPERATURE,
            si.SensorID.INSTRUMENT_DATE_TIME,
            si.SensorID.ERROR_FLAG,
        ]

        hex_data = si.create_hex_from_decimal(si.SubModel.SeaFET2, raw_decimal, enabled_sensors)

        assert (
            hex_data
            == "03D7210A216F080AC305D429615C18BBC2DA94D7A1B0DFFFFFFF000000FFFFFFCA965D7C36392ED7CC6B0108"
        )

    def test_deep_seapHOx(self):
        raw_decimal = "DSPHOX00391,2026-12-04T00:00:15, 0000,  236492, 4618577, 5145041, 8379893, 8385459,  553821,  2193, 2622.719, 17.142, 0.601499, 23856, 65532"
        enabled_sensors = [
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.STRAIN_GAUGE_PRESSURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
            si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE,
            si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE,
            si.SensorID.SEAFET_PH_EXTERNAL,
            si.SensorID.PH_VK,
            si.SensorID.PH_IB,
            si.SensorID.PH_IK,
            si.SensorID.RELATIVE_HUMIDITY,
            si.SensorID.INTERNAL_TEMPERATURE,
            si.SensorID.INSTRUMENT_DATE_TIME,
            si.SensorID.ERROR_FLAG,
        ]

        hex_data = si.create_hex_from_decimal(si.SubModel.SeapHox2, raw_decimal, enabled_sensors)

        assert (
            hex_data
            == "039BCC0A3EB808735D0891296A58186FDB4679514E81D17FDDF57FF3B3FFF5D332A4BF0F0000"
        )

    def test_pHyre(self):
        raw_decimal = "PHYRE00000,2026-10-14T21:20:45, 0008,  697306,  697363, 5224628, 5223202, 5822273, 5740997, 10025739"
        enabled_sensors = [
            si.SensorID.PHYRE_PH_EXTERNAL,
            si.SensorID.PHYRE_PH_INTERNAL,
            si.SensorID.PHYRE_TEMPERATURE_EXTERNAL,
            si.SensorID.PHYRE_TEMPERATURE_INTERNAL,
            si.SensorID.PH_VK,
            si.SensorID.PH_IB,
            si.SensorID.PH_IK,
            si.SensorID.INSTRUMENT_DATE_TIME,
            si.SensorID.ERROR_FLAG,
        ]

        hex_data = si.create_hex_from_decimal(si.SubModel.pHyre, raw_decimal, enabled_sensors)

        assert hex_data == "4FB8B44FB3220AA3DA0AA41358D7415799C598FB0B3262AEAD0008"

    def test_pHyreCAT(self):
        raw_decimal = "PHYRECAT00000,2026-10-14T21:21:41, 0008,  697306,  697356, 5224616, 5223201, 5822599, 5741028, 10026103, 221583, 672462, 525677, 2725,2667100,1582634"
        enabled_sensors = [
            si.SensorID.TEMPERATURE,
            si.SensorID.CONDUCTIVITY,
            si.SensorID.STRAIN_GAUGE_PRESSURE,
            si.SensorID.STRAIN_GAUGE_PRESSURE_TEMPERATURE,
            si.SensorID.SBE63_DISSOLVED_OXYGEN_PHASE,
            si.SensorID.SBE63_DISSOLVED_OXYGEN_TEMPERATURE,
            si.SensorID.PHYRE_PH_EXTERNAL,
            si.SensorID.PHYRE_PH_INTERNAL,
            si.SensorID.PHYRE_TEMPERATURE_EXTERNAL,
            si.SensorID.PHYRE_TEMPERATURE_INTERNAL,
            si.SensorID.PH_VK,
            si.SensorID.PH_IB,
            si.SensorID.PH_IK,
            si.SensorID.INSTRUMENT_DATE_TIME,
            si.SensorID.ERROR_FLAG,
        ]

        hex_data = si.create_hex_from_decimal(si.SubModel.pHyreCAT, raw_decimal, enabled_sensors)

        assert (
            hex_data
            == "03618F0A42CE08056D0AA528B25C18262A4FB8A84FB3210AA3DA0AA40C58D8875799E498FC773262AEE50008"
        )
