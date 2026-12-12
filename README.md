# Car Motion Check

A test page for a phone in a car. It decides, live, whether the phone's motion comes only from the car
(driving, turns, braking, road vibration) or from a person moving or touching the phone.

**Open it on the phone:** https://lvc-cld.github.io/car-motion-check/

Status: prototype. The detector was developed and tested on simulated data. This page is for the first tests
with real phones.

## How to use it

1. Open the link on the phone and press **Start**. Allow motion and location access when asked.
2. Follow the test steps on the page: first on a table, then in a car with a passenger.
   **The driver must not handle the phone.**
3. Press **Stop**, then **Save CSV** or **Share CSV** to keep the recording.

## Privacy

All processing happens in the phone's browser. Nothing is sent anywhere. The recording contains motion data,
GPS speed and course, but no position.

## Files

- `index.html`: the page.
- `detector.js`: the detector. It is a copy of the Python reference version in a private project, and it was
  checked to give the same decisions on simulated trips.
