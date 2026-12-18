# The two lights of Bell Sound

*A fictional night watch in three Studio scenes. The log, its keepers and the island are invented. The pictures come from the solvers.*

![A cyan loop hangs above an amber loop. As the viewpoint rises and falls, a dark opening widens and narrows.](media/ring-watch.png)

**Look into the blue ring.** Keep your eyes on the patch of black inside it for one whole turn of the lamp. The fluid is stopped for all 64 frames.

## First watch, 19:10

At Bell Sound the schoolhouse has two front doors. They built the second one upstairs after the winter the beach moved into the first floor. On the last Thursday of the month the oldest pupil takes the mail across the causeway, sleeps at the light and brings back the weather book.

This was Nell's Thursday. She took a fresh pencil, a heel of bread, and the question every pupil wanted answered. Why did the light have three names if the tower had only two lamps?

**In the book**

Wind west. Chimney drawing well. Replaced one cracked pane in the lower door.

**At the terminal**

Run `swirltran smoke`. Follow one bright fold until it rolls back on itself. Press Space. Pick the patch of darkness enclosed by the fold. Advance a frame with `.` and see if you can still point to the same patch. A shape made of smoke can outlive the particular smoke that drew it. Quit with `q`.

## Low water, 23:40

The keeper let Nell wind the brass drum that pulled the tide pencil across its paper. She asked about the lamps.

"Yellow for the landing. Blue for the outer stair. Which one did you see from school?"

"White."

He held out his hand for the bread. They ate it sitting on the warm lid of the battery chest. Down in the sound the current split against the old pier. A string of bladderwrack came back past the same pile twice.

**In the book**

Tide pencil sticking at the join. Cleaned the teeth with a pin.

**At the terminal**

Run `swirltran karman`. Pick one side of the obstacle and watch the wake shed a curl. Wait for the next curl on that same side. Look across the wake halfway through the wait. The alternating pattern gives the scene a clock of its own. This is a cylinder wake in a model channel. The island has no measured tide series here.

## Last watch, 04:20

The keeper laid the old weather books on the floor in order of height. The thinnest was the year the roof blew away. Nell stood on that one first.

From the round window the two lamps made one white stitch in the dark. On the next book a blue lip showed above it. On the thick green volume, the one with the replacement roof and the whole inventory of nails, she could see a thread of sea between the lights.

On the sill someone had cut three little marks. The lowest was just the height of a child's eyes.

**In the book**

Both lamps steady. White light visible from the lower mark. Left the green book on the floor for next Thursday.

**At the terminal**

Run `swirltran 3d` in a live color POSIX terminal. On Windows use the Linux build in WSL2, or play the loop above.

1. Press Space early. Press `f` to hold the view. Save a reference with `s`.
2. Tap `i` six times. Watch the dark opening in the cyan ring. Save again. Return with `z` and try six taps of `k`.
3. Press `z`. Press `.` once. The camera now holds while the fluid advances two lattice steps. See which edge moves this time.
4. Press `m` to see where local rotation outweighs strain. A luminous dye trail can disappear in this view. Press `m` again to return, `f` to release the view and Space to resume.

The window in the story and the frozen field pose the same question. What moved during the observation? The colors on screen identify the two dyes. The white stitch belongs to the story. The model has no lamps, coastline or navigation data.

## Rebuild the loop

From the checkout, in a directory without `ring-watch.png` at its root, run

```sh
fpm run --profile release --example ring_watch
fpm run --profile release -- --verify-png ring-watch.png
```

[The Fortran example](../example/ring_watch.f90) advances the rings to step 14 once. It hides the box, renders 64 views at 16 frames per second and crops an equal black margin from all sides. At a quarter turn the eye is high, at half it is centered, at three quarters it is low. A viewer that lacks animated PNG support shows the centered frame. The example preserves an existing file of the same name.

## Notes from the margins

- **Composition.** In [Hokusai's *Under the Wave off Kanagawa*](https://www.metmuseum.org/art/collection/search/39799), Fuji occupies the hollow of the wave. Try looking at the small shape held inside the large one first. Here the dark opening carries the action. Cropping the margins and removing the box leaves it room to change without crossing a bright wire.
- **Voice.** The [National Archives guide to lighthouse logbooks](https://www.archives.gov/research/military/logbooks/lighthouses.html) describes brief weather observations interleaved with repairs and station life. The little entries above borrow that economy. The rest is what a pupil might remember and a log might leave out.
- **Evidence.** The [camera and fluid notes](math/ring-view.md) derive the row displacement, explain what each color measures and show how two flows with identical curl can look different in the second view. The [gallery](gallery.md) collects the other scenes.
